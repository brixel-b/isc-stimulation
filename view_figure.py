# %% View any figure script of the repository in VS Code (open THIS file, edit SCRIPT, then "Run Cell" or Shift+Enter).
# Do not open and run the figure scripts themselves: many refuse to run because their figure already exists (frozen record).
# Nothing is saved in the repository; the figure is shown below and a copy goes to a temporary folder.
import os, sys
sys.path.insert(0, r'C:\Users\berna\isc_runs\isc-stimulation')   # the repository root, always (a reused kernel may have __file__ from another script)
from show_figures import run

SCRIPT = 'dfnhm/examples/fig_bottleneck_v9.py'     # path relative to the repository root
ARGS = []                                       # command-line arguments as strings, e.g. ['33'] for demo_plot_mb_network.py

_ = run(SCRIPT, *ARGS)

# %%
