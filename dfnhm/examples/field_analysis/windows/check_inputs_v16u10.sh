#!/usr/bin/env bash
# check_inputs_v16u10.sh (2 Jan 2027; REPRODUCE_v16u10.md step 2): inputs of the v16u10 stage-1a run on the server.
# Expects the worktree ~/isc_v16u10 and the server clone ~/isc_pp (reference states out/robust_cal_v1, not in git).
set -u
W=$HOME/isc_v16u10; P=$HOME/isc_pp/dfnhm/examples/out; ok=1
cd "$W" || exit 1
echo "worktree commit: $(git -C "$W" log -1 --format=%h)   clean: $(git -C "$W" status --porcelain --untracked-files=no | grep -vc '\.pyc$')"
n=$(grep -c -e 's+3.5_H20_L1/v16u8/r' -e 's+3.5_H20_L1/v16u8/seg' MANIFEST_robust_cal_v1_20270102.sha256)
grep -e 's+3.5_H20_L1/v16u8/r' -e 's+3.5_H20_L1/v16u8/seg' MANIFEST_robust_cal_v1_20270102.sha256 | sed "s|dfnhm/examples/out|$P|" | sha256sum -c --quiet \
  && echo "OK refs ($n files)" || { echo "FAIL refs"; ok=0; }
cmp dfnhm/examples/out/p2n_pp_v16u9_s2/2a_choice.json "$P/p2n_pp_v16u9_s2/2a_choice.json" && echo "OK cal" || { echo "FAIL cal"; ok=0; }
cmp dfnhm/examples/out/link_inj2p4_v1.json "$P/link_inj2p4_v1.json" && echo "OK link" || { echo "FAIL link"; ok=0; }
sha256sum dfnhm/examples/out/p2n_pp_v16u9_s2/2a_choice.json dfnhm/examples/out/link_inj2p4_v1.json
[ -e dfnhm/examples/out/scen_gk9_v30_seq ] && { echo "FAIL output folder already exists"; ok=0; }
[ $ok = 1 ] && echo "ALL OK" || echo "NOT OK"
