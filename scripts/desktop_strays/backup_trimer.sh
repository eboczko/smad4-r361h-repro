#!/usr/bin/env bash
# backup_trimer.sh — back up full_trimer_energy_min to the Seagate, then VERIFY the copy.
# Does NOT delete anything. It prints "VERIFIED — safe to delete" (and the exact rm command)
# only when the drive byte-for-byte matches the source; otherwise "MISMATCH — do NOT delete".
set -euo pipefail

SRC="/home/rad/Desktop/eboczko/full_trimer_energy_min"
DEST="/mnt/seagate/smad4_backup_20261103/eboczko/full_trimer_energy_min"
LOG="$HOME/Desktop/trimer_backup_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
hum(){ numfmt --to=iec "$1" 2>/dev/null || echo "${1}B"; }

echo "=== trimer backup — $(date '+%F %T') ==="
[[ -d "$SRC" ]] || { echo "SRC missing: $SRC"; exit 1; }
grep -q ' /mnt/seagate ' /proc/mounts || { echo "Seagate not mounted at /mnt/seagate — plug it in."; exit 1; }

need=$(du -sb "$SRC" | awk '{print $1}')
avail=$(df -B1 --output=avail /mnt/seagate | tail -1 | tr -d ' ')
echo "Source: $(hum "$need")   Seagate free: $(hum "$avail")"
(( avail > need + need/20 )) || { echo "Not enough free space on the Seagate."; exit 1; }

mkdir -p "$DEST"
echo "=== copying (NTFS-safe: -rt -L --modify-window=1) ==="
nice -n 19 ionice -c3 rsync -rt -L --partial --modify-window=1 --info=stats2 "$SRC/" "$DEST/"

echo "=== verifying (re-compare source vs drive) ==="
diff_out="$(rsync -rtn -L --modify-window=1 --itemize-changes "$SRC/" "$DEST/" | grep -E '^(>|c|\*)' || true)"
sb=$(du -sb "$SRC" | awk '{print $1}'); db=$(du -sb "$DEST" | awk '{print $1}')
echo "source: $(hum "$sb")   drive: $(hum "$db")"
echo "----------------------------------------------------------"
if [[ -z "$diff_out" ]]; then
  echo "VERIFIED — the drive matches the source. Safe to delete."
  echo "To delete, run:   rm -rf '$SRC'"
else
  echo "MISMATCH — do NOT delete. These files still differ / didn't copy:"
  echo "$diff_out" | head -20
  echo "(Re-run this script — rsync --partial resumes — until it says VERIFIED.)"
  exit 2
fi
echo "Log: $LOG"
