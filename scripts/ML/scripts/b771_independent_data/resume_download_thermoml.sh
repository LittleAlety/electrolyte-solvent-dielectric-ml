#!/bin/bash
# Resume-only-missing-ranges for the ThermoML archive parts, then assemble + verify.
set -u
URL="https://data.nist.gov/od/ds/mds2-2422/ThermoML.v2020-09-30.tgz"
TOTAL=189433115
EXPECT_SHA="231161b5e443dc1ae0e5da8429d86a88474cb722016e5b790817bb31c58d7ec2"
N=8
DIR="data/raw/thermoml_full_dl"
CHUNK=$(( (TOTAL + N - 1) / N ))
mkdir -p "$DIR"

# small sleep to ensure killed curls released
sleep 2

pids=()
for i in $(seq 0 $((N-1))); do
  START=$(( i * CHUNK ))
  END=$(( START + CHUNK - 1 ))
  if [ $END -ge $TOTAL ]; then END=$((TOTAL-1)); fi
  TLEN=$(( END - START + 1 ))
  CUR=$(stat -c %s "$DIR/part_$i" 2>/dev/null || echo 0)
  if [ "$CUR" -ge "$TLEN" ]; then
    echo "part_$i already complete ($CUR)" >> "$DIR/resume.log"
    continue
  fi
  RSTART=$(( START + CUR ))
  REND=$END
  (
    curl -sL --retry 5 --max-time 1800 -r ${RSTART}-${REND} "$URL" >> "$DIR/part_$i"
    echo "part_$i resumed from $CUR to $(stat -c %s "$DIR/part_$i")" >> "$DIR/resume.log"
  ) &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done

# assemble
: > "$DIR/Thermoml_full.tgz"
for i in $(seq 0 $((N-1))); do cat "$DIR/part_$i" >> "$DIR/Thermoml_full.tgz"; done
SZ=$(stat -c %s "$DIR/Thermoml_full.tgz")
GOT=$(sha256sum "$DIR/Thermoml_full.tgz" | awk '{print $1}')
{
  echo "final_size=$SZ expected=$TOTAL"
  echo "sha256=$GOT expected=$EXPECT_SHA"
  if [ "$GOT" = "$EXPECT_SHA" ]; then echo "VERIFIED_OK"; else echo "SHA_MISMATCH"; fi
  echo "RESUME_DONE"
} >> "$DIR/resume.log"
