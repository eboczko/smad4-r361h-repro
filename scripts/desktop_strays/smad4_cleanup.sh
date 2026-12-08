#!/usr/bin/env bash
# smad4_cleanup.sh — DRY-RUN-BY-DEFAULT deletion of REGENERABLE gmx_MMPBSA byproducts.
#
# Cleans BOTH roots:   /home/rad/Desktop/eboczko   and   /home/rad/Desktop/claude_out
# Deletes ONLY regenerable files; never raw trajectories, never the partner KRAS data,
# and never a directory where a gmx_MMPBSA job is currently running (auto-detected via
# pwdx and fenced off by its top-level campaign directory).
#
#   SCRATCH (regenerable gmx_MMPBSA working output):
#     _GMXMMPBSA_*   *.mmxsa   PAIRWISE_PER_FRAME.csv   DECOMP_PAIRS.csv
#   DERIVED (regenerable trajectories):
#     combined_* *_fit.xtc COM_traj_* sampled_* full_noPBC* full_whole* *protein_viz* analysis.xtc
#   KEPT ALWAYS: raw md_*.xtc, FINAL_RESULTS_MMPBSA.*, DECOMP_SUMMARY.*, topologies, FF, scripts, figures.
#
# These are exactly the categories excluded from the Seagate backup (they rebuild from the
# raw trajectories). Regenerable, but NOT on the backup — deleting means re-running scoring
# if ever needed again.
#
# USAGE
#   ./smad4_cleanup.sh                 # DRY RUN: list what would be freed, delete nothing
#   ./smad4_cleanup.sh --delete        # delete (prompts you to type YES first)
#   ./smad4_cleanup.sh --delete --yes  # delete without the prompt
#
# TOGGLES (both on by default):
#   DELETE_SCRATCH=0 / DELETE_DERIVED=0   skip a category
#   FRESH_MIN=20                          skip any file modified within N minutes (in-use guard)
#   FORCE_SCRATCH=1                       delete scratch even inside a live job dir (NOT advised)

set -euo pipefail

ROOTS=( "/home/rad/Desktop/eboczko" "/home/rad/Desktop/claude_out" )
CLAUDE_OUT="/home/rad/Desktop/claude_out"
FRESH_MIN="${FRESH_MIN:-20}"
DELETE_SCRATCH="${DELETE_SCRATCH:-1}"
DELETE_DERIVED="${DELETE_DERIVED:-1}"
FORCE_SCRATCH="${FORCE_SCRATCH:-0}"

DO_DELETE=0; ASSUME_YES=0
for a in "$@"; do case "$a" in
  --delete) DO_DELETE=1 ;; --yes) ASSUME_YES=1 ;; --dry-run|"") ;;
  *) echo "unknown arg: $a" >&2; exit 2 ;;
esac; done

for R in "${ROOTS[@]}"; do
  case "$R" in */eboczko|*/claude_out) : ;; *) echo "Refusing unexpected root: $R" >&2; exit 1 ;; esac
  [[ -d "$R" ]] || { echo "Root not found: $R" >&2; exit 1; }
done

STAMP="$(date +%Y%m%d_%H%M%S)"
LOGDIR="$CLAUDE_OUT/cleanup_logs"; mkdir -p "$LOGDIR"
LIST="$LOGDIR/cleanup_candidates_${STAMP}.tsv"
SKIP="$LOGDIR/cleanup_inflight_${STAMP}.txt"
LOG="$LOGDIR/cleanup_${STAMP}.log"
log(){ printf '%s %s\n' "$(date '+%F %T')" "$*" | tee -a "$LOG"; }
hum(){ numfmt --to=iec "$1" 2>/dev/null || echo "${1}B"; }

SCRATCH_NAMES=( '_GMXMMPBSA_*' '*.mmxsa' 'PAIRWISE_PER_FRAME.csv' 'DECOMP_PAIRS.csv' )
DERIVED_NAMES=( 'combined_*.xtc' '*_fit.xtc' 'COM_traj_*.xtc' 'sampled_*.xtc' \
                'full_noPBC*.xtc' 'full_whole*.xtc' '*protein_viz*.xtc' 'analysis.xtc' )

# ---- detect live gmx_MMPBSA jobs and fence off their campaign dirs ----
mapfile -t ACTIVE_LEAVES < <(for p in $(pgrep -f 'gmx_MMPBSA' 2>/dev/null || true); do pwdx "$p" 2>/dev/null || true; done | awk '{print $2}' | sort -u)
EXCLUDE_DIRS=()
for d in "${ACTIVE_LEAVES[@]:-}"; do
  [[ -n "${d:-}" ]] || continue
  EXCLUDE_DIRS+=( "$d" )
  case "$d" in "$CLAUDE_OUT"/*) rest="${d#"$CLAUDE_OUT"/}"; EXCLUDE_DIRS+=( "$CLAUDE_OUT/${rest%%/*}" ) ;; esac
done
# dedup exclude dirs
if [[ ${#EXCLUDE_DIRS[@]} -gt 0 ]]; then
  mapfile -t EXCLUDE_DIRS < <(printf '%s\n' "${EXCLUDE_DIRS[@]}" | sed 's:/*$::' | sort -u)
fi

SCORING="$(pgrep -af 'gmx_MMPBSA|MMPBSA\.py' || true)"
if [[ -n "$SCORING" ]]; then
  echo "gmx_MMPBSA run(s) ACTIVE — fencing off their campaign directories:"
  printf '   FENCED: %s\n' "${EXCLUDE_DIRS[@]:-<none resolved>}"
  if [[ ${#EXCLUDE_DIRS[@]} -eq 0 && "$FORCE_SCRATCH" != "1" ]]; then
    echo "   Could not resolve the live job dirs via pwdx — skipping SCRATCH for safety."
    DELETE_SCRATCH=0
  fi
  # analysis.xtc is the standard gmx_MMPBSA input (-ct analysis.xtc); never delete while scoring runs
  _t=(); for p in "${DERIVED_NAMES[@]}"; do [[ "$p" == "analysis.xtc" ]] || _t+=("$p"); done
  DERIVED_NAMES=("${_t[@]}")
  echo "   analysis.xtc protected from derived deletion while scoring is live."
fi

# ---- gather candidates across both roots ----
find_cat(){ local root="$1"; shift; local pats=("$@") fx=(); local i
  for i in "${!pats[@]}"; do [[ $i -gt 0 ]] && fx+=( -o ); fx+=( -name "${pats[$i]}" ); done
  find "$root" -type d \( -name Israel_Replicates -o -name cleanup_logs \) -prune -o \
       -type f \( "${fx[@]}" \) -printf '%s\t%p\n'
}
: > "$LIST.all"
for R in "${ROOTS[@]}"; do
  [[ "$DELETE_SCRATCH" == "1" ]] && find_cat "$R" "${SCRATCH_NAMES[@]}" | sed 's/^/SCRATCH\t/' >> "$LIST.all" || true
  [[ "$DELETE_DERIVED" == "1" && ${#DERIVED_NAMES[@]} -gt 0 ]] && find_cat "$R" "${DERIVED_NAMES[@]}" | sed 's/^/DERIVED\t/' >> "$LIST.all" || true
done
[[ -s "$LIST.all" ]] || { echo "Nothing matched — nothing to delete."; exit 0; }

# ---- fence off live campaign dirs ----
if [[ ${#EXCLUDE_DIRS[@]} -gt 0 ]]; then
  EF="$LOGDIR/exclude_${STAMP}.txt"; printf '%s\n' "${EXCLUDE_DIRS[@]}" > "$EF"
  awk -F'\t' -v EF="$EF" 'BEGIN{while((getline l<EF)>0){sub(/\/+$/,"",l);ex[++n]=l}}
    {p=$3;k=1;for(i=1;i<=n;i++){pre=ex[i]"/";if(substr(p,1,length(pre))==pre){k=0;break}}if(k)print}' "$LIST.all" > "$LIST.ex"
else cp "$LIST.all" "$LIST.ex"; fi
nfenced=$(( $(wc -l < "$LIST.all") - $(wc -l < "$LIST.ex") ))

# ---- in-use guard (freshly modified or open files) ----
: > "$SKIP"
for R in "${ROOTS[@]}"; do find "$R" -type f -mmin -"$FRESH_MIN" -printf '%p\n' 2>/dev/null >> "$SKIP" || true; done
if command -v lsof >/dev/null 2>&1; then
  lsof -F n -c gmx -c mdrun -c python -c gmx_MMPBSA 2>/dev/null | sed -n 's/^n//p' >> "$SKIP" || true
else echo "NOTE: lsof not found — relying on the ${FRESH_MIN}-min freshness guard only."; fi
sort -u "$SKIP" -o "$SKIP"
awk -F'\t' 'NR==FNR{s[$0]=1;next} !($3 in s)' "$SKIP" "$LIST.ex" > "$LIST"
nskip=$(( $(wc -l < "$LIST.ex") - $(wc -l < "$LIST") ))

# ---- report ----
echo "============================================================"
echo "SMAD4 cleanup — $( [[ $DO_DELETE == 1 ]] && echo DELETE || echo 'DRY RUN' )   $(date '+%F %T')"
echo "Roots: ${ROOTS[*]}   (partner KRAS + live job dirs excluded)"
echo "Fenced live-job files: $nfenced   In-use files skipped: $nskip"
echo "------------------------------------------------------------"
total=0
for cat in SCRATCH DERIVED; do
  b=$(awk -F'\t' -v c="$cat" '$1==c{s+=$2} END{print s+0}' "$LIST")
  n=$(awk -F'\t' -v c="$cat" '$1==c{n++} END{print n+0}' "$LIST")
  if [[ "$n" -gt 0 ]]; then printf "  %-8s %7d files   %s\n" "$cat" "$n" "$(hum "$b")"; fi
  total=$(( total + b ))
done
echo "------------------------------------------------------------"
printf "  TOTAL to free: %s   (%d files)\n" "$(hum "$total")" "$(wc -l < "$LIST")"
echo "  Disk now:"; df -h / | sed 's/^/    /'
echo "  Full candidate list: $LIST"
echo "============================================================"

if [[ "$DO_DELETE" != "1" ]]; then
  echo "DRY RUN — nothing deleted. Review the list, then re-run with --delete."; exit 0
fi
if [[ "$ASSUME_YES" != "1" ]]; then
  printf 'Permanently delete %s across %d files? Type YES: ' "$(hum "$total")" "$(wc -l < "$LIST")"
  read -r ans; [[ "$ans" == "YES" ]] || { echo "Aborted — nothing deleted."; exit 1; }
fi
log "DELETING $(wc -l < "$LIST") files, $(hum "$total")"
freed=0; ndel=0
while IFS=$'\t' read -r cat size path; do
  if rm -f -- "$path" 2>>"$LOG"; then freed=$((freed+size)); ndel=$((ndel+1)); printf 'DEL\t%s\t%s\n' "$size" "$path" >> "$LOG"
  else log "FAILED: $path"; fi
done < "$LIST"
log "DONE — deleted $ndel files, freed $(hum "$freed")"
echo "  Disk now:"; df -h / | sed 's/^/    /'
echo "Log: $LOG"
