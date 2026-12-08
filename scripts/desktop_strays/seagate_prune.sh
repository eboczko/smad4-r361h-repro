#!/usr/bin/env bash
# seagate_prune.sh — DRY-RUN-BY-DEFAULT deletion of stale SMAD4 archive on the Seagate.
# Hard-scoped to  /mnt/seagate/Evan_Boczko_Research/smad4_simulations  — it cannot touch
# smad4_backup_20261103 or anyone else's folder.
#
#  (1) WHOLE-FOLDER delete: remove the stale sim folders in WHOLE_DELETE entirely.
#  (2) PRUNE full_trimer/: KEEP primary trajectories (final.xtc, md_*.xtc); delete only the
#      regenerable mmpbsa scratch + intermediate/derived trajectories inside it.
#
# THIS DRIVE IS THE ARCHIVE — there is no backup behind it. Deletions are PERMANENT.
#
# USAGE
#   ./seagate_prune.sh                      # DRY RUN: list everything + totals, delete nothing
#   ./seagate_prune.sh --delete             # delete, prompts for YES (foreground)
#   nohup ./seagate_prune.sh --delete --yes >~/Desktop/seagate_prune_run.out 2>&1 &   # background

set -euo pipefail
BASE="/mnt/seagate/Evan_Boczko_Research/smad4_simulations"
case "$BASE" in */Evan_Boczko_Research/smad4_simulations) : ;; *) echo "bad BASE"; exit 1;; esac
[[ -d "$BASE" ]] || { echo "BASE not found: $BASE"; exit 1; }
grep -q ' /mnt/seagate ' /proc/mounts || { echo "Seagate not mounted"; exit 1; }

WHOLE_DELETE=(
  full_trimer_old v2_sims_smad4 full_trimer_energy_min
  smad4b1 smad4b2 smad4b3 smad4b5
  msmad4b1 msmad4b2 msmad4b3 msmad4b5
  v2_msmad4b1 1U7V_SMAD4_SMAD2 1U7F_SMAD4_SMAD3 smad4_solo
)
PRUNE_DIR="$BASE/full_trimer"
PRUNE_NAMES=( '*.mmxsa' '_GMXMMPBSA_*' 'full_noPBC*.xtc' 'full_whole*.xtc' \
              'combined_*.xtc' 'COM_traj_*.xtc' 'sampled_*.xtc' 'analysis.xtc' )

DO_DELETE=0; ASSUME_YES=0
for a in "$@"; do case "$a" in
  --delete) DO_DELETE=1;; --yes) ASSUME_YES=1;; ""|--dry-run) ;;
  *) echo "unknown arg: $a"; exit 2;; esac; done

STAMP=$(date +%Y%m%d_%H%M%S)
LOG="$HOME/Desktop/seagate_prune_${STAMP}.log"
PLIST="$HOME/Desktop/seagate_prune_candidates_${STAMP}.txt"
mkdir -p "$(dirname "$LOG")" 2>/dev/null || true
if ! : > "$LOG" 2>/dev/null; then LOG="/tmp/seagate_prune_${STAMP}.log"; PLIST="/tmp/seagate_prune_candidates_${STAMP}.txt"; : > "$LOG"; fi
hum(){ numfmt --to=iec "$1" 2>/dev/null || echo "${1}B"; }
say(){ printf '%s\n' "$*" | tee -a "$LOG"; }

say "=== Seagate prune — $( [[ $DO_DELETE == 1 ]] && echo DELETE || echo 'DRY RUN') — $(date '+%F %T') ==="
say "BASE: $BASE"

# ---- validate whole-delete targets ----
TARGETS=()
for name in "${WHOLE_DELETE[@]}"; do
  case "$name" in *..*|*/*|smad4_backup_*|"") say "SKIP unsafe: '$name'"; continue;; esac
  d="$BASE/$name"
  if [[ -d "$d" ]]; then TARGETS+=( "$d" ); else say "  (absent, skip): $name"; fi
done

say "--- (1) WHOLE FOLDERS to delete ---"
whole_bytes=0
for d in "${TARGETS[@]}"; do
  b=$(du -sb "$d" 2>/dev/null | awk '{print $1}'); b=${b:-0}; whole_bytes=$((whole_bytes+b))
  say "  $(hum "$b")	$d"
done

# ---- (2) prune list inside full_trimer ----
: > "$PLIST"
if [[ -d "$PRUNE_DIR" ]]; then
  fx=(); for i in "${!PRUNE_NAMES[@]}"; do [[ $i -gt 0 ]] && fx+=( -o ); fx+=( -name "${PRUNE_NAMES[$i]}" ); done
  find "$PRUNE_DIR" -type f \( "${fx[@]}" \) -printf '%s\t%p\n' > "$PLIST" 2>/dev/null || true
fi
prune_bytes=$(awk -F'\t' '{s+=$1} END{print s+0}' "$PLIST"); prune_n=$(wc -l < "$PLIST")
say "--- (2) PRUNE inside full_trimer (keeps final.xtc / md_*.xtc) ---"
say "  $(hum "$prune_bytes")	$prune_n files (mmpbsa scratch + intermediate/derived xtc)"
say "  list: $PLIST"

total=$((whole_bytes+prune_bytes))
say "------------------------------------------------------------"
say "  TOTAL to free: $(hum "$total")"
say "  Drive now: $(df -h /mnt/seagate | awk 'NR==2{print $4" free ("$5" used)"}')"
say "============================================================"

if [[ $DO_DELETE != 1 ]]; then
  say "DRY RUN — nothing deleted. Review, then: nohup bash $0 --delete --yes >~/Desktop/seagate_prune_run.out 2>&1 &"
  exit 0
fi
if [[ $ASSUME_YES != 1 ]]; then
  printf 'Permanently delete %s from the Seagate ARCHIVE (no backup behind it)? Type YES: ' "$(hum "$total")"
  read -r ans; [[ "$ans" == "YES" ]] || { echo "Aborted — nothing deleted."; exit 1; }
fi

say "$(date '+%F %T') deleting ${#TARGETS[@]} whole folders..."
for d in "${TARGETS[@]}"; do say "  rm -rf $d"; if rm -rf -- "$d"; then say "    ok"; else say "    FAILED $d"; fi; done
say "$(date '+%F %T') pruning full_trimer ($prune_n files)..."
freed=0; n=0
while IFS=$'\t' read -r size path; do
  if rm -f -- "$path"; then freed=$((freed+size)); n=$((n+1)); else say "  FAILED $path"; fi
done < "$PLIST"
say "$(date '+%F %T') DONE — removed ${#TARGETS[@]} folders + $n prune files (prune freed $(hum "$freed"))."
say "  Drive now: $(df -h /mnt/seagate | awk 'NR==2{print $4" free ("$5" used)"}')"
