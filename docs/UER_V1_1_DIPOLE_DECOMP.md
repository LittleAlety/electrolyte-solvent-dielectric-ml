# U11-D04 — Dipole fluctuation decomposed into self and cross terms (acetonitrile)

Fixed-charge MD (`openff-2.1.0` + NAGL AM1-BCC), 216 molecules, 298.15 K,
30 ps equilibration + 300 ps production, PME (conducting boundaries).

## Decomposition

```
<M^2> = sum_i <mu_i^2>  (self)  +  sum_{i!=j} <mu_i . mu_j>  (cross)
Kirkwood g_K = <M^2> / (N <mu^2>)
```

| quantity | value |
|---|---:|
| per-molecule rms dipole | 3.67 D |
| self term Σ<μ_i²> | 3.235e−56 C²m² |
| cross term Σ_{i≠j}<μ_i·μ_j> | 2.184e−56 C²m² |
| cross / total | **40.3 %** |
| **Kirkwood g_K** | **1.675 ± 0.208** (block SE, 8 blocks) |
| ε from the same run (300 ps) | 26.2 (noisy, see note) |

## Reading

- **g_K > 1 with 40 % of the fluctuation coming from cross (orientational)
  correlations** means acetonitrile's dielectric response is genuinely
  collective: a single-molecule (L0) description cannot capture it, which is
  exactly the L1→L3 information question (H-U11-04).
- The absolute ε from a short fluctuation average remains unstable: 300 ps here
  gave 26.2 while 1 ns seeds gave 22.2/20.7/19.6. So ε is **not** reported as a
  value; only the structural decomposition is.
- Finite-size note: g_K from <M²> in a periodic box is size dependent; a
  size-scaling check (N = 216 / 512) is the next step before quoting g_K.

Status: decomposition COMPLETE for acetonitrile (QC-C); other solvents pending.
