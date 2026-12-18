#!/bin/bash
# Parallel range download of the ThermoML archive, then concatenate + verify sha256.
set -u
URL="https://data.nist.gov/od/ds/mds2-2422/ThermoML.v2020-09-30.tgz"
TOTAL=189433115
EXPECT_SHA="231161b5e443dc1ae0e5da8429d86a88474cb722016e5b790817bb31c58d7ec2"
N=8
DIR="data/raw/thermoml_full_dl"
mkdir -p "$DIR"
CHUNK=$(( (TOTAL + N - 1) / N ))

pids=()
for i in $(seq 0 $((N-1))); do
  START=$(( i * CHUNK ))
  END=$(( START + CHUNK - 1 ))
  if [ $END -ge $TOTAL ]; then END=$((TOTAL-1)); fi
  ( curl -sL --retry 3 -r ${START}-${END} -o "$DIR/part_$i" "$URL" ; echo "part_$i exit=$? size=$(stat -c %s "$DIR/part_$i" 2>/dev/null)" >> "$DIR/par.log" ) &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done

echo "=== assembling ===" >> "$DIR/par.log"
: > "$DIR/Thermoml_full.tgz"
for i in $(seq 0 $((N-1))); do cat "$DIR/part_$i" >> "$DIR/Thermoml_full.tgz"; done
SZ=$(stat -c %s "$DIR/Thermoml_full.tgz" 2>/dev/null)
GOT=$(sha256sum "$DIR/Thermoml_full.tgz" | awk '{print $1}')
{
  echo "final_size=$SZ expected=$TOTAL"
  echo "sha256=$GOT"
  echo "expected=$EXPECT_SHA"
  if [ "$GOT" = "$EXPECT_SHA" ]; then echo "VERIFIED_OK"; else echo "SHA_MISMATCH"; fi
  echo "PARALLEL_DONE"
} >> "$DIR/par.log"
