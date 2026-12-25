# The 9 field-like networks: where every result lives and how to reproduce it

Written 25 Dec 2026, before the scaling-shift sensitivity runs, so the current state can be restored exactly.
Everything listed is in git (branch `inv1`) and frozen (`chattr +i`, SHA-256 manifests at the repository root).
Paths are relative to `dfnhm/examples` unless stated.

## Networks
| Network | Origin | Pre-stimulation baseline | Kinematic states |
|---|---|---|---|
| 27 | first ensemble (seeds 27–50) | `out/baseline_v1/v16u8/r27.json` (step D) | `out/scen_k9_v18/v16u8/r27.json`, `seg_27.npz` (pre, K0, K9o) |
| 59, 87, 194, 199, 202, 218, 231, 247 | ensemble E1 (seeds 51–250; field-like: s1 > 0.02 and ΔS < −0.02) | not evaluated in step D | `out/scen_e1_v24/v16u8/r<seed>.json`, `seg_<seed>.npz` (pre, K0, K9o) |

Common model: G1 = `v16u8` (v16 upper bound, 8 m), 160 m domain, closed edge (`P2N_BC=noflow`),
global scaling `out/p2n/v16u8_L160_noflow/2a_choice.json` (M14 shift +3.0, H 20 m, line source).

## Results per state (all 9 networks)
| What | Output | Script | Manifest |
|---|---|---|---|
| Local gains G, bridges K9o, both GK9o | `out/scen_gk9_v25/v16u8/r<seed>.json`, `seg_<seed>.npz` (b_pre, b_G, b_K9o, b_GK9o) | `field_analysis/windows/scen_v25.py` | `MANIFEST_gk9_20261225.sha256`, `MANIFEST_seg_fieldlike_20261225.sha256` |
| Pooled GK9o signatures | `out/gk9_summary_v1.json` | `gk9_summary_v1.py` | `MANIFEST_gk9_20261225.sha256` |
| Step-by-step states | `out/scen_seq_e1_v20/`, `out/scen_seq_e1_v20b/` (network 231 extra state) | `scen_v20.py` | `MANIFEST_seq_e1_20261225.sha256` |
| Bridge ablation | `out/abl_e1_v20/` | `scen_v20.py` | `MANIFEST_abl_e1_20261225.sha256` |
| Flow-change maps | `out/flowchange_multi_v2/` | `flowchange_multi_v2.py` | `MANIFEST_flowchange_multi_20261225.sha256` |
| Bottleneck vs response | `out/bottleneck_e1_v2.json` | `bottleneck_e1_v2.py` | `MANIFEST_bottleneck_e1_20261225.sha256` |
| H-B field test (pre-registered) | `out/hb_field_v1.json` | `hb_field_v1.py` | `MANIFEST_hb_field_20261225.sha256` |
| Pair pattern (pre-registered) | `out/pairpat_v1.json`, `pairpat_states_v1.json`, `pairpat_k0_v2.json` | `pairpat_*.py` | `MANIFEST_pairpat_20261225.sha256` |

## Check that nothing has changed
From the repository root: `python3 -I tools/verify_manifests.py`. Expected on 25 Dec: no missing entry; the only hash mismatches
are 21 code files changed in documented commits before 24 Dec (22 Dec audit fixes and amendments, 12 Dec solver work,
`isc_style.py` PNG-only change). Any other mismatch means a frozen result was altered.

## Reproduce from scratch
1. Network states: `REPRODUCE_E1.md` (E1 on the server) and the GK9o line there
   (`K9_BUDGET=5 SCEN=G,K9o,GK9o python3 scen_v25.py v16u8 --np 1 --seeds <seed> --out <new folder>`).
2. Always write to a NEW output folder and compare with the frozen files (`seg_*.npz` arrays with `numpy.allclose`, JSON values).
3. Known platform effect: bridge selection in K9o can flip on floating-point ties. On 25 Dec, networks 194 and 231 chose a different
   bridge in the cloud workspace than on the server. Reproductions on another machine can therefore differ for those networks;
   the frozen files are the reference.

## Software
Python 3.13 with numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (server, `REPRODUCE_E1.md`).

## Reproduction check, network 27 (25 Dec 2026, 18:50)
`scen_v25.py` rerun for network 27 (G, K9o, GK9o) into a fresh folder in the cloud workspace and compared with the frozen
`out/scen_gk9_v25/v16u8`: all 11 arrays of `seg_27.npz` bit-identical; all 2,531 values of the states in `r27.json` identical.
All 71 network-27 result files in `out/` are in git and frozen.
