# Model checks of 31 Dec 2026 – 1 Jan 2027: how to reproduce

Run from `dfnhm/examples/field_analysis/windows` with `python3 -I -B` (env `isc`, or the cloud workspace). Each script refuses to
overwrite its outputs; outputs are frozen (`chattr +i` on Linux) and listed in the manifest at the repository root.
Inputs they read are all in git: `out/scen_gk9_v28`, `out/scen_gk9_v29_link` (registered pre′ states), `out/pathmaps_v1`,
`out/p2n/v16u8_L160_noflow/2a_choice.json`, `out/link_inj2p4_v1.json`.

| What | Registration | Command | Output | Manifest | Commit (script / results) |
|---|---|---|---|---|---|
| Transient verification against the stimulation records | `verify_transient_prereg.md` | `python3 -I -B verify_transient_v1.py` | `out/verify_transient_v1/` | (see log, 31 Dec) | 9867cc45 / 6927e02c |
| Weakest-link locations (descriptive) | none | `python3 -I -B bottleneck_locations_v1.py` | `out/bottleneck_locations_v1/` | MANIFEST_bottleneck_locations_20270101.sha256 | 161e5724 / see log |
| Step D on v16u9 and v16u8 control, 9 networks | `stepd_v16u9_prereg.md` | `python3 -I -B baseline_v2.py v16u9 --np 2`, same with `v16u8ctl`, then each with `--summary` | `out/stepd_v16u9_v1/` | MANIFEST_stepd9_20270101.sha256 | 4959d88c / f01662a4 |
| Step D on G1 (descriptive) | none | `python3 -I -B baseline_v3.py v16u8g1 --np 2`, then `--summary` | `out/stepd_g1_v1/` | MANIFEST_stepd_g1_20270101.sha256 | f7301ba4 / 6f53af62 |
| pre′ as a function of the shift: reproduction check | in `p2n_pp_prereg.md` | `python3 -I -B check_preprime_v1.py` | `out/preprime_check_v1.json` | committed frozen | b079d7ad / 27c2c701 |
| Recalibration on pre′, stage 1 (96 cells) | `p2n_pp_prereg.md` + `p2n_pp_amend1.md` | `OMP_NUM_THREADS=1 python3 -I -B p2n_run_v3.py --np 2` | `out/p2n_pp_v16u9_s1/` | MANIFEST_p2n_pp_s1_<date>.sha256 | 161e5724 / see log |
| Recalibration on pre′, stage 2 (full grid, only if stage 1 says so) | same | `REPRODUCE_p2n_pp.md` (server) | `out/p2n_pp_v16u9/` | — | 27c2c701 |

Timing in the 2-core cloud workspace: step D about 14 min per set of 9 networks; stage 1 about 45 min; the others under a minute.
Figures of 31 Dec (`fig_seq_verify_v10.py` → `fig_seq_verify_v9`, `fig_field_model_netrise_v2.py`) are in `MANIFEST_sens_steady_20261231.sha256`.

## Code edited after an older manifest was written
The full-history check of 1 Jan found 23 files whose current content differs from a manifest written earlier (shared code such as
`isc_style.py`, `dfnhm/flow.py`, and two scripts of record reused under the same name on 28 Dec: `scen_v26.py` and `gk9_summary_v2.py`,
frozen on 25 Dec for the shift sensitivity, then rewritten for gk9b). Every manifest version is in git history; the commit holding each one
is listed in `dfnhm/examples/out/manifest_code_versions_20270101.csv`. To reproduce an older result, check out that commit's file:
`git show <commit>:<path> > <new file name>`. The 522 PDF entries of older manifests were removed from the tree on 25 Dec and are in git at
66d94a0c. Outputs listed under another base folder were all found by content.
