# REPRODUCE_v16u10: stage 1a (step-by-step states at C1) on the Hetzner server

Registered in dfnhm/examples/field_analysis/windows/v16u10_prereg.md. Run only after the prereg is approved and tagged.
All commands are typed ON YOUR LAPTOP (PowerShell); each one logs in to the server with ssh.

Why a worktree: the server clone ~/isc_pp holds the stage-2 outputs as untracked files that git now also tracks, so `git checkout`
there would refuse to run. A separate worktree at the registered commit leaves ~/isc_pp untouched. The reference states
(out/robust_cal_v1, not in git) are read from ~/isc_pp by absolute path.

1. Create the worktree at the registered commit (prints the commit):
   ssh root@2.30.133.169 'cd ~/isc_pp && git fetch -q origin && git worktree add --detach ~/isc_v16u10 <COMMIT> && git -C ~/isc_v16u10 log -1 --format=%h'

2. Check the inputs (must print OK three times, then the two hashes to compare with the prereg):
   ssh root@2.30.133.169 'cd ~/isc_v16u10 && grep -e "s+3.5_H20_L1/v16u8/r" -e "s+3.5_H20_L1/v16u8/seg" MANIFEST_robust_cal_v1_20270102.sha256 | sed "s|dfnhm/examples/out|$HOME/isc_pp/dfnhm/examples/out|" | sha256sum -c --quiet && echo OK refs; cmp dfnhm/examples/out/p2n_pp_v16u9_s2/2a_choice.json ~/isc_pp/dfnhm/examples/out/p2n_pp_v16u9_s2/2a_choice.json && echo OK cal; cmp dfnhm/examples/out/link_inj2p4_v1.json ~/isc_pp/dfnhm/examples/out/link_inj2p4_v1.json && echo OK link; sha256sum dfnhm/examples/out/p2n_pp_v16u9_s2/2a_choice.json dfnhm/examples/out/link_inj2p4_v1.json'

3. Start the run in a new tmux session "seq" (log ~/seq.log):
   ssh root@2.30.133.169 'tmux new -d -s seq "source ~/venv_p2n/bin/activate && cd ~/isc_v16u10/dfnhm/examples/field_analysis/windows && export K9_BUDGET=5 LINK_FILE=$HOME/isc_v16u10/dfnhm/examples/out/link_inj2p4_v1.json OMP_NUM_THREADS=1 && python3 -I -B scen_v30_seq.py v16u8 --cal-file ../../out/p2n_pp_v16u9_s2/2a_choice.json --ref-states $HOME/isc_pp/dfnhm/examples/out/robust_cal_v1/s+3.5_H20_L1 --np \$(nproc) 2>&1 | grep --line-buffered -v -e RuntimeWarning -e rp.=.float > ~/seq.log; echo EXIT \${PIPESTATUS[0]} >> ~/seq.log"'

4. Progress (expect 9 when done; EXIT line at the end of the log):
   ssh root@2.30.133.169 'ls ~/isc_v16u10/dfnhm/examples/out/scen_gk9_v30_seq/s+3.5_H20_L1/v16u8/r*.json 2>/dev/null | wc -l; tail -3 ~/seq.log'

5. Pack and hash, then copy to the laptop and hash there (the two hashes must match):
   ssh root@2.30.133.169 'cd ~/isc_v16u10/dfnhm/examples/out && tar czf ~/scen_gk9_v30_seq.tgz scen_gk9_v30_seq && sha256sum ~/scen_gk9_v30_seq.tgz'
   scp root@2.30.133.169:~/scen_gk9_v30_seq.tgz C:\Users\berna\isc_runs\
   Get-FileHash C:\Users\berna\isc_runs\scen_gk9_v30_seq.tgz -Algorithm SHA256
