# Validation notes

Validation scope: workspace directory relocation, shared asset paths, representative local research utilities, Git worktree integrity, and publication boundaries.

On 2026-12-18, all **37 tests** in the representative suite passed from the new English workspace root. The previously failing Windows mock-launcher test also passed after relocation. This is not a claim that every historical test passes.

```shell
python -m unittest discover -s tests/unified
python -m pytest tests/ML/test_numerics.py tests/ML/test_pathing.py tests/HB/test_decision_state.py tests/HB/test_orca_input.py tests/HB/test_xtb_real_output.py tests/unified/test_paths.py -q -p no:cacheprovider
```

Directory relocation checks use the new English root without an old-root alias. Local migration records retain worktree HEADs, original indexes, file hashes, complete archive-member verification, and the subsequent permission-recovery supplement. Historical files with pre-existing syntax problems remain historical evidence; migration did not repair their scientific code.

No new ORCA/xTB calculation, cluster job, full scientific benchmark, or clean-environment dependency resolution was performed for the directory rename. Standalone users must provision the external assets and toolchain required by their selected workflow.
