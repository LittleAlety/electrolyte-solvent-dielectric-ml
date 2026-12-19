"""Analyze consistency between WP register and evidence files."""
import csv
import json
import re
from pathlib import Path
import sys

WS = Path(__file__).resolve().parents[4]
EV = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
WP_PATH = WS / "00_project_management" / "work_packages" / "WORK_PACKAGE_REGISTER.csv"

def main():
    r = list(csv.DictReader(open(WP_PATH, encoding='utf-8')))
    wp_status = {x['wp_id']: x['status'] for x in r}

    inconsistencies = []
    for f in sorted(EV.glob('*.json')):
        txt = f.read_text(encoding='utf-8')
        wps = set(re.findall(r'UER0[0-9]{2}', txt))
        if wps:
            for wp in wps:
                status = wp_status.get(wp)
                if status == 'pending':
                    inconsistencies.append((f.name, wp, 'pending'))
                elif status == 'blocked_resource':
                    inconsistencies.append((f.name, wp, 'blocked_resource'))

    print(f"Evidence-WP consistency check: {len(inconsistencies)} potential issues")
    for file, wp, status in sorted(inconsistencies)[:20]:
        print(f"  {file} references {wp} (status={status})")

    # Check WP status vs evidence_ids
    print("\nWPs with evidence_ids but not done:")
    for x in r:
        if x['evidence_ids'].strip() and x['status'] != 'done':
            print(f"  {x['wp_id']}: {x['status']} has {len(x['evidence_ids'].split(','))} evidence entries")

    return 0

if __name__ == '__main__':
    sys.exit(main())
