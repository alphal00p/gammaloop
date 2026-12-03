# Massive $b\bar{b}$ Forward–Backward Asymmetry at the $Z$ Pole (LO, NLO & NNLO QCD)

Benchmark configuration for pure-$Z$ $e^+e^- \to Z^* \to b\bar{b}(+X)$ following Bernreuther et al. (`arXiv:1611.07942`):

- $M_Z = 91.1876\text{ GeV}$, $M_W = 80.385\text{ GeV}$ ($\sin^2\theta_W = 0.22290$, via `aEWM1 = 132.195`, `Gf = 1.1663787e-5`)
- $m_b = 4.89\text{ GeV}$ (on-shell / pole mass via `OS` override on `external_pdg_set = [-5, 5]`), $m_{u,d,s,c} = 0$, $\alpha_s^{(5)}(M_Z) = 0.118$, $\mu_R = m_{\text{UV}} = M_Z$
- `WZ = 0.0` (LU requires real propagator poles) with `e_cm = 91.19 GeV` so the common scalar factor $1/(s - M_Z^2)^2$ is finite and cancels identically in $A_{\text{FB}} = N/D$, $D_k/D_0$, and $A_k$ (shifts $A_{\text{FB}}^{(0)}$ by $-2 \times 10^{-10}$ relative).
- Chiral UV scheme: `uv.lorentz_scheme = "ndr"` (1L–3L open-fermion-line anticommuting $\gamma_5$).
- Mixed higher-loop on-shell woods: `uv.local_uv_cts_from_expanded_4d_integrands = true` with `explicit_orientation_sum_only = true`.
- Cut-coinciding threshold subtraction: `skip_thresholds_that_are_cuts = false` with `subtraction.local_ct_settings.soft_pinch_damping.enabled = true`.

## Verified LO & NLO Benchmark (`NLO/epem_z_bbx_NLO.toml`)

```bash
./target/release/gammaloop -n --clean-state ./examples/cli/epem_z_bbx/NLO/epem_z_bbx_NLO.toml run generate_lo generate_nlo -c quit
./target/release/gammaloop -n ./examples/cli/epem_z_bbx/NLO/epem_z_bbx_NLO.toml run integrate_lo integrate_nlo -c quit
```

| Quantity | GammaLoop (`2M` LO / `4M` NLO samples) | Reference (`arXiv:1611.07942` / pole-mass NLO) | Pull |
|---|---:|---:|---:|
| $A_{\text{FB}}^{(0)}$ | `0.15013 ± 0.00084` | `0.15121` | `-1.28σ` |
| $D_1 / D_0$ (inclusive pole-mass NLO) | `+0.04307 ± 0.00016` | `+0.04313` | `-0.37σ` |
| $A_1 = N_1/N_0 - D_1/D_0$ | `-0.03196 ± 0.00853` | `-0.0290` | `-0.35σ` |
| $A_{\text{FB}}^{\text{NLO}}$ (unexpanded) | `0.14553 ± 0.00147` | `0.1468` | `-0.86σ` |

## NNLO Graph Inventory & UBELIX / `gammaboard` Sizing (`NNLO/epem_z_bbx_NNLO.toml`)

`run generate_diagrams` generates **68 total master graphs** (3 min 25 s) for 5-flavour pure-$Z$ $e^+e^- \to Z \to b\bar{b}$:

- **38 non-singlet master graphs** (`select_non_singlet`):
  - 23 pure gluonic/ghost (`GL002..004, GL010..012, GL024..027, GL102..108, GL111..119` subset)
  - 12 light-quark gluon bubbles (`GL052..054` $d$, `GL085..087` $s$, `GL135..137` $u$, `GL139..141` $c$ — i.e., **3 unique topologies** $\times 4$ identical massless flavours, so only **29 unique non-singlet topologies** need to be integrated if scaling `GL052..054` by $n_l = 4$)
  - 3 secondary $b$-loop non-singlet
- **30 singlet / secondary-$b\bar{b}$ graphs** (handled separately from NDR non-singlet):
  - 12 pure tree-level $Z \to q\bar{q}, g^* \to b\bar{b}$ (`GL044..046, GL077..079, GL151..153, GL157..159`, no UV loops)
  - 16 light-quark 2L axial-triangle interference (`GL048..051, GL081..084, GL143..146, GL147..150`)
  - 2 $b$-loop singlet (`GL109, GL110`, requiring the $t$-quark triangle partner for anomaly cancellation)

### Measured Release-Mode Per-Graph Generation Costs (Projected-4D Mixed `OS` + `Ndr`)

| Graph | Generation + Compile Wall Time | Peak RSS |
|---|---:|---:|
| `GL026` (triple-gluon) | `2m 43s` | `2.75 GiB` |
| `GL118` (4-cut 2L virtual) | `5m 40s` | `5.3 GiB` |
| `GL053` (`OS` 2L over `MUV` light-quark bubble) | `7m 34s` | `9.2 GiB` |
| `GL116` (heavy Spenso tensor contraction) | `32m 52s` | `6.45 GiB` |
| 6-graph set (`GL003 GL026 GL053 GL103 GL116 GL118`) | `38m 47s` | `44.2 GiB` |

### Per-Graph Submission Workflow (UBELIX / `gammaboard`)

1. Generate the shared 68-graph diagram state once:
   ```bash
   ./target/release/gammaloop -n --clean-state ./examples/cli/epem_z_bbx/NNLO/epem_z_bbx_NNLO.toml run generate_diagrams -c quit
   ```
2. For each non-singlet graph `G` (copy the diagram state to a per-job state directory; request **16–32 GiB RAM** and **1–2 h** for generation, then farm out Monte Carlo integration on UBELIX via `gammaboard`):
   ```bash
   cp -a ./examples/cli/epem_z_bbx/NNLO/gammaloop_state "./state_${G}"
   ./target/release/gammaloop -n -s "./state_${G}" ./examples/cli/epem_z_bbx/NNLO/epem_z_bbx_NNLO.toml run generate_graph -D "graph=${G}" -c quit
   ./target/release/gammaloop -n -s "./state_${G}" ./examples/cli/epem_z_bbx/NNLO/epem_z_bbx_NNLO.toml run integrate_graph -D "graph=${G}" -D cores=16 -D n_max=20000000 -c quit
   ```
