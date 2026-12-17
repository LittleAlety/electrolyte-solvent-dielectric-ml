# Reproduce PLAN B v7.5.1

Use the repository environment and the frozen public parent in the completion report. The new ORCA evidence and molecular dipole traces are included. Source URLs and SHA256 are frozen in EXTERNAL_INPUTS.json. Preserve source file bytes when fetching the upstream inputs. Verify each against the manifest before running the corresponding analysis.

```text
python scripts/b751_transfer/run_full_cohort_transfer.py
python scripts/b752_mixture/rebuild_mixture_rule_comparison.py
python scripts/b752_mixture/run_hbd_hba_factorial.py
python scripts/b753_liquid/expand_safe_liquid_panel.py
python scripts/b753_liquid/run_strict_panel_ablation.py
python scripts/b754_multipoles/analyze_pilot.py
```

The two OpenMM preflight entry points are run_drude_preflight.py and run_amoeba_acetonitrile.py. Use OpenMM 8.6.1 with the appropriate Reference plugin or an independently validated equivalent. The initial jobs used the script defaults; the longer preflights used `--equilibrate 1250 --samples 80 --stride 40`. The output seed values and NPT inputs are in the paired system JSON records. The local Windows plugin loader needed an ASCII installation path. The WHU default interpreter did not provide OpenMM.

The original preparatory batch report and B750 completion summary concern earlier snapshots. The unified ORCA ledger in outputs/b751_transfer is the v7.5.1 coverage source.
