#!/usr/bin/env bash
# smad4_backup.sh — vetted, DRY-RUN-BY-DEFAULT backup of the SMAD4 project to a
# hard drive physically attached to the lab server (YULRADSIMLABP01).
#
# Design goals (why this isn't just `cp -r`):
#   * Runs SERVER-LOCAL only. Nothing goes through the Mac or the network.
#   * Backs up OUR science only. The partner KRAS runs (Israel_Replicates) are
#     excluded — not ours, ~284 GiB, "never modify".
#   * NEVER corrupts a running job: any trajectory/checkpoint that is currently
#     being written (open by gmx/mdrun, or freshly modified) is SKIPPED.
#   * NEVER starves a running job: the copy runs at idle CPU + idle I/O priority
#     so mdrun's checkpoint writes always win.
#   * NEVER deletes. Purely additive (no rsync --delete). Re-runnable/resumable.
#   * Default scope = RAW trajectories + key files. Three "approve-to-add"
#     buckets (regenerable/derived, pre-project legacy, equilibration) are OFF
#     until you opt in.
#
# USAGE
#   ./smad4_backup.sh                 # (no DEST) -> list candidate drives, exit
#   DEST=/media/rad/<LABEL>/smad4_backup_$(date +%Y%m%d) ./smad4_backup.sh
#                                     # DRY RUN: what would copy, sizes, free space
#   DEST=... ./smad4_backup.sh --go           # perform the copy
#   DEST=... ./smad4_backup.sh --verify       # re-check dest == source (size+mtime)
#   DEST=... ./smad4_backup.sh --checksum-verify   # slow, checksum-based re-check
#
# APPROVE-TO-ADD (off by default; prepend to the command):
#   INCLUDE_DERIVED=1   analysis-derived trajectories
#                       (combined_* / *_fit.xtc / COM_traj_* / sampled_* /
#                        full_noPBC* / full_whole* / *protein_viz* / analysis.xtc)
#   INCLUDE_LEGACY=1    pre-project full_trimer_energy_min runs (~86 GiB)
#   INCLUDE_EQUIL=1     equilibration trajectories (npt*/nvt*.xtc; their
#                       .gro/.cpt/.tpr are always kept regardless)
#
# EXCLUDED BY DEFAULT (regenerable gmx_MMPBSA scoring scratch; prepend to keep):
#   INCLUDE_SCORING_INTERMEDIATES=1
#        keep _GMXMMPBSA_* working files, *.mmxsa result bundles, and
#        PAIRWISE_PER_FRAME.csv (~170 GB). FINAL_*/energy_summary CSVs kept either way.
#
# TUNABLES
#   FRESH_MIN=20   a .xtc/.trr/.cpt/.edr modified within this many minutes is
#                  treated as possibly in-flight and skipped (lsof refines this).

set -euo pipefail

############################  CONFIG — CONFIRM THESE  ############################
# Destination hard-drive mount on the server. Leave empty to list candidates.
DEST="${DEST:-}"

# Source roots (server-local). Each copies into a same-named subdir of DEST.
# Partner KRAS (Israel_Replicates) is deliberately absent.
SRC_ROOTS=(
  "/home/rad/Desktop/eboczko"
  "/home/rad/Desktop/claude_out"
)
#################################################################################

FRESH_MIN="${FRESH_MIN:-20}"
INCLUDE_DERIVED="${INCLUDE_DERIVED:-0}"
INCLUDE_LEGACY="${INCLUDE_LEGACY:-0}"
INCLUDE_EQUIL="${INCLUDE_EQUIL:-0}"
INCLUDE_SCORING_INTERMEDIATES="${INCLUDE_SCORING_INTERMEDIATES:-0}"

MODE="dryrun"
case "${1:-}" in
  --go)              MODE="go" ;;
  --verify)          MODE="verify" ;;
  --checksum-verify) MODE="cksum" ;;
  ""|--dry-run|--dryrun) MODE="dryrun" ;;
  *) echo "unknown argument: $1" >&2; exit 2 ;;
esac

log(){ printf '%s %s\n' "$(date '+%F %T')" "$*"; }
commas(){ sed 's/,//g'; }   # strip rsync's thousands separators

# ---- Drive discovery -----------------------------------------------------------
if [[ -z "$DEST" ]]; then
  echo "DEST is not set. Candidate drives on this server:"
  echo "----- lsblk -----"
  lsblk -o NAME,SIZE,FSTYPE,RM,MOUNTPOINT,LABEL 2>/dev/null || true
  echo "----- mounts under /media /mnt /run/media -----"
  df -hT 2>/dev/null | awk 'NR==1 || $NF ~ "^/media|^/mnt|^/run/media"' || true
  echo
  echo "Then re-run with DEST set to <mountpoint-from-above>/smad4_backup_$(date +%Y%m%d), e.g.:"
  echo "  DEST=/mnt/seagate/smad4_backup_$(date +%Y%m%d) bash $0"
  exit 0
fi

# ---- Destination sanity --------------------------------------------------------
mkdir -p "$DEST"
[[ -w "$DEST" ]] || { echo "DEST not writable: $DEST" >&2; exit 1; }

src_dev=$(stat -c %d "${SRC_ROOTS[0]}" 2>/dev/null || echo 0)
dst_dev=$(stat -c %d "$DEST"            2>/dev/null || echo 1)
if [[ "$src_dev" == "$dst_dev" ]]; then
  echo "WARNING: DEST looks like it is on the SAME filesystem as the source —"
  echo "         that is not an off-disk backup. Check you picked the external drive."
  if [[ "$MODE" == "go" ]]; then
    read -r -p "Type YES to proceed anyway: " a; [[ "$a" == "YES" ]] || exit 1
  fi
fi

LOGDIR="$DEST/backup_logs"; mkdir -p "$LOGDIR"
STAMP="$(date +%Y%m%d_%H%M%S)"
RUNLOG="$LOGDIR/backup_${STAMP}.log"

# ---- Exclude rules -------------------------------------------------------------
EXC=(--exclude='Israel_Replicates/' --exclude='*KRAS*/')   # partner, belt & suspenders
if [[ "$INCLUDE_DERIVED" != "1" ]]; then
  EXC+=(--exclude='combined_*.xtc' --exclude='*_fit.xtc' --exclude='COM_traj_*.xtc'
        --exclude='sampled_*.xtc'  --exclude='full_noPBC*.xtc' --exclude='full_whole*.xtc'
        --exclude='*protein_viz*.xtc' --exclude='analysis.xtc')
fi
if [[ "$INCLUDE_EQUIL" != "1" ]]; then
  EXC+=(--exclude='npt.xtc' --exclude='npt_*.xtc' --exclude='nvt.xtc'
        --exclude='nvt_*.xtc' --exclude='npt_weak*.xtc' --exclude='npt_free*.xtc')
fi
if [[ "$INCLUDE_LEGACY" != "1" ]]; then
  EXC+=(--exclude='full_trimer_energy_min/')
fi
# Regenerable gmx_MMPBSA scoring scratch (~170 GB) unless explicitly kept.
# Final/curated results (FINAL_*, energy_summary.csv, status.json, VERDICT.txt) are NOT matched here.
if [[ "$INCLUDE_SCORING_INTERMEDIATES" != "1" ]]; then
  EXC+=(--exclude='_GMXMMPBSA_*' --exclude='*.mmxsa' --exclude='PAIRWISE_PER_FRAME.csv')
fi

# ---- In-flight skip list (running-MD safety) -----------------------------------
SKIP="$LOGDIR/skiplist_${STAMP}.txt"; : > "$SKIP"
for root in "${SRC_ROOTS[@]}"; do
  [[ -d "$root" ]] || continue
  find "$root" -type f \( -name '*.xtc' -o -name '*.trr' -o -name '*.cpt' -o -name '*.edr' \) \
       -mmin -"$FRESH_MIN" -print 2>/dev/null >> "$SKIP" || true
done
if command -v lsof >/dev/null 2>&1; then
  lsof -F n -c gmx -c mdrun 2>/dev/null | sed -n 's/^n//p' \
    | grep -E '\.(xtc|trr|cpt|edr|log)$' >> "$SKIP" 2>/dev/null || true
else
  echo "NOTE: lsof not found — relying on the ${FRESH_MIN}-min freshness guard only." | tee -a "$RUNLOG"
fi
sort -u "$SKIP" -o "$SKIP"
NSKIP=$(wc -l < "$SKIP" | tr -d ' ')

# ---- rsync option sets (filesystem-aware) --------------------------------------
# Detect the destination filesystem. NTFS/exFAT/FAT (incl. ntfs-3g/fuseblk) cannot
# store POSIX permissions, ownership, or symlinks, so `-a` would emit a flood of
# chown/chmod errors AND make --verify report false differences on every re-run.
# On those filesystems use a portable set: copy recursively, preserve mtimes with a
# 1s tolerance (NTFS timestamp granularity), and DEREFERENCE symlinks so the backup
# holds real files (watch the dry-run total — a symlink to a big file is copied whole).
DEST_FS=$( { findmnt -n -o FSTYPE --target "$DEST" 2>/dev/null || stat -f -c %T "$DEST" 2>/dev/null; } | head -1 )
case "$DEST_FS" in
  ntfs|ntfs3|fuseblk|vfat|exfat|msdos|*fat*)
     PORTABLE=1; RS_COMMON=(-rt -L --partial --modify-window=1) ;;
  *) PORTABLE=0; RS_COMMON=(-a --partial) ;;
esac
RS_DRY=(-n --stats "${RS_COMMON[@]}")
RS_GO=(--human-readable --info=stats2,progress2 "${RS_COMMON[@]}")

# Convert the absolute skip paths into per-root anchored rsync excludes.
root_skipfile(){
  local root="$1" out="$2"; : > "$out"
  [[ -s "$SKIP" ]] || return 0
  while IFS= read -r f; do
    case "$f" in "$root"/*) printf -- '- /%s\n' "${f#"$root"/}" >> "$out" ;; esac
  done < "$SKIP"
}

run_rsync(){  # args: extra-opts... -- src/ dest/
  local -a opts=(); while [[ "$1" != "--" ]]; do opts+=("$1"); shift; done; shift
  local src="$1" dst="$2" rc=0
  set +e
  if [[ "$MODE" == "go" ]]; then
    nice -n 19 ionice -c3 rsync "${opts[@]}" "$src" "$dst" 2>&1 | tee -a "$RUNLOG"
  else
    rsync "${opts[@]}" "$src" "$dst" 2>&1 | tee -a "$RUNLOG"
  fi
  rc=${PIPESTATUS[0]}
  set -e
  case $rc in 0|23|24) ;; *) log "rsync exited rc=$rc"; exit $rc ;; esac
}

# ---- Report header -------------------------------------------------------------
{
echo "============================================================"
echo "SMAD4 backup — mode: $MODE   $(date '+%F %T')"
echo "DEST: $DEST"
echo "DEST filesystem: ${DEST_FS:-unknown}$( [[ "${PORTABLE:-0}" == 1 ]] && printf '  (portable mode: dereferencing symlinks, not storing POSIX perms)' )"
echo "Sources: ${SRC_ROOTS[*]}"
echo "Excluding partner KRAS (Israel_Replicates)."
printf "Approve-to-add buckets: derived=%s legacy=%s equil=%s | scoring-intermediates=%s\n" \
       "$INCLUDE_DERIVED" "$INCLUDE_LEGACY" "$INCLUDE_EQUIL" "$INCLUDE_SCORING_INTERMEDIATES"
echo "In-flight files skipped (running-MD safety): $NSKIP  (see $SKIP)"
echo "============================================================"
} | tee -a "$RUNLOG"

[[ "$NSKIP" -gt 0 ]] && { echo "Skipped (in-flight) files:"; sed 's/^/  /' "$SKIP"; } | tee -a "$RUNLOG"

# ---- Estimate / copy / verify --------------------------------------------------
total_need=0; total_size=0
for root in "${SRC_ROOTS[@]}"; do
  if [[ ! -d "$root" ]]; then echo "MISSING source (skipped): $root" | tee -a "$RUNLOG"; continue; fi
  sub="$(basename "$root")"; dst="$DEST/$sub/"
  rexc="$LOGDIR/skip_${sub}_${STAMP}.rsync"; root_skipfile "$root" "$rexc"
  mkdir -p "$dst"

  case "$MODE" in
    verify|cksum)
      echo "--- VERIFY $root ---" | tee -a "$RUNLOG"
      extra=(); [[ "$MODE" == "cksum" ]] && extra=(-c)
      run_rsync -n -i "${extra[@]}" "${RS_COMMON[@]}" "${EXC[@]}" --exclude-from="$rexc" -- "$root/" "$dst"
      ;;
    dryrun|go)
      echo "--- $MODE $root -> $dst ---" | tee -a "$RUNLOG"
      # always estimate first (also before a real copy, for the space check)
      est="$LOGDIR/est_${sub}_${STAMP}.txt"
      rsync "${RS_DRY[@]}" "${EXC[@]}" --exclude-from="$rexc" "$root/" "$dst" > "$est" 2>>"$RUNLOG" || true
      need=$(awk -F': ' '/Total transferred file size/{print $2}' "$est" | awk '{print $1}' | commas); need=${need:-0}
      size=$(awk -F': ' '/Total file size/{print $2}'            "$est" | awk '{print $1}' | commas); size=${size:-0}
      nfil=$(awk -F': ' '/Number of regular files transferred/{print $2}' "$est" | commas); nfil=${nfil:-0}
      total_need=$(( total_need + need )); total_size=$(( total_size + size ))
      awk 'NR>1' "$est" >> "$RUNLOG" 2>/dev/null || true
      printf "  selected: %s | to copy now: %s | files to copy: %s\n" \
             "$(numfmt --to=iec $size 2>/dev/null || echo ${size}B)" \
             "$(numfmt --to=iec $need 2>/dev/null || echo ${need}B)" "$nfil" | tee -a "$RUNLOG"
      ;;
  esac
done

if [[ "$MODE" == "verify" || "$MODE" == "cksum" ]]; then
  echo "Verify done. Any '>f' / 'c' lines above are files that differ or are missing on the drive." | tee -a "$RUNLOG"
  echo "No such lines == drive matches source." | tee -a "$RUNLOG"
  exit 0
fi

# Space check (uses 'to copy now' total + 3% margin)
avail=$(df -B1 --output=avail "$DEST" | tail -1 | tr -d ' ')
need_margin=$(( total_need + total_need/33 ))
{
echo "------------------------------------------------------------"
echo "TOTAL selected:   $(numfmt --to=iec $total_size 2>/dev/null || echo ${total_size}B)"
echo "TOTAL to copy now:$(numfmt --to=iec $total_need 2>/dev/null || echo ${total_need}B)"
echo "DEST free space:  $(numfmt --to=iec $avail 2>/dev/null || echo ${avail}B)"
echo "------------------------------------------------------------"
} | tee -a "$RUNLOG"

if (( need_margin > avail )); then
  echo "ABORT: not enough free space on the drive for this selection (need ~$(numfmt --to=iec $need_margin 2>/dev/null))." | tee -a "$RUNLOG"
  echo "Options: pick a bigger drive, or leave the approve-to-add buckets off." | tee -a "$RUNLOG"
  exit 1
fi

if [[ "$MODE" == "dryrun" ]]; then
  echo "DRY RUN only — nothing was written. Re-run with --go to copy." | tee -a "$RUNLOG"
  exit 0
fi

# ---- GO: real copy -------------------------------------------------------------
for root in "${SRC_ROOTS[@]}"; do
  [[ -d "$root" ]] || continue
  sub="$(basename "$root")"; dst="$DEST/$sub/"
  rexc="$LOGDIR/skip_${sub}_${STAMP}.rsync"
  log "COPYING $root/ -> $dst"
  run_rsync "${RS_GO[@]}" "${EXC[@]}" --exclude-from="$rexc" -- "$root/" "$dst"
done

# Manifest of what now lives on the drive
find "$DEST" -path "$LOGDIR" -prune -o -type f -printf '%s\t%p\n' > "$LOGDIR/manifest_${STAMP}.tsv" 2>/dev/null || true
ncopied=$(wc -l < "$LOGDIR/manifest_${STAMP}.tsv" | tr -d ' ')
log "DONE. Files now on drive: $ncopied. Manifest: $LOGDIR/manifest_${STAMP}.tsv"
echo "Next: DEST=$DEST $0 --verify   # confirm the drive matches the source" | tee -a "$RUNLOG"
