# v16u10 amendment 1 (2 Jan 2027, ~04:20): shell wrappers for the server commands. Written before the run; no model, code or reading changes.

Windows PowerShell strips double quotes inside the ssh command strings of REPRODUCE_v16u10.md, so step 2 failed on the server with a
bash syntax error (nothing was run). The same commands are now in two scripts called without inner quotes:
- check_inputs_v16u10.sh: the input checks of step 2 (reference hashes from the manifest, cal and link files equal to ~/isc_pp's, their
  SHA-256, worktree commit and cleanliness, output folder absent); prints ALL OK or NOT OK.
- run_v16u10_seq.sh: the command of step 3 (same environment, arguments and log filter); log ~/seq_v16u10.log (refused if it exists),
  ending "EXIT <python exit code>".
The run therefore uses the commit that adds these scripts; the registered code (scen_v30_seq.py, rebuild_io_v2.py, inputs) is unchanged
from b4524f09 (tag v16u10-prereg-20270102), which `git diff b4524f09 <run commit> -- '*.py'` shows empty.
Dry test in the cloud with a HOME laid out like the server: ALL OK, hashes 820d7fb9... and 386cf56c... .
