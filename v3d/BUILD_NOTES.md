# dfnWorks build in the cloud workspace (8 Dec 2026, about 21:37-21:55)

Purpose: feasibility check for a 3D DFN check of the 2D (dfnhm) conclusions. Not used for any result yet.

## What was built (all from GitHub source; Docker Hub and bitbucket/gitlab are blocked here)
- LaGriT  github.com/lanl/LaGriT  commit c260143 (4 Dec 2026), `cmake .. && make` -> LaGriT/build/lagrit
- FEHM    github.com/lanl/FEHM    commit 77d00ea (30 Oct 2025), `cd src; make` (gfortran 13 from apt) -> FEHM/src/xfehm (V3.6.3)
- dfnWorks github.com/lanl/dfnWorks commit 265286e (1 Dec 2026): DFNGen (make), DFNTrans (make), pydfnworks (pip install . in venv/, Python 3.13)
- PFLOTRAN not built (source on bitbucket, blocked; would need PETSc from conda-forge). FEHM is used as flow solver instead.
- ~/.dfnworksrc points to the binaries; PETSc/PFLOTRAN entries are placeholders (petsc_dummy/, /bin/false) because pydfnworks
  prints those paths unconditionally.

## Fix needed (local patch, documented)
Current LaGriT writes compressed STOR files by default; pydfnworks' correct_stor_file() assumes the uncompressed layout and
writes a truncated *_vol_area.stor that FEHM cannot read ("Bad integer ... storsx_read.f").
Patch in venv copy of pydfnworks/dfnGen/meshing/mesh_dfn/lagrit_merge_mesh.py (original kept as .orig):
    dump / stor / full_mesh / mo_all / ascii   ->   dump / stor / full_mesh / mo_all / ascii / scalar / none
Alternative for production: pin a LaGriT release matching the dfnWorks release.

## Tests run (runs/fehm_example)
1. dfnWorks example fehm_example (100 -> 21 connected fractures, 4068 nodes): generation, meshing, aperture-corrected STOR,
   FEHM transient run; mass conservation 0. PASS.
2. Toy constant-rate injection (1e-3 kg/s at node 4064, observers at 15 m and 35 m, 0.1 day) with a no-injection baseline:
   runs, full-precision pressure history via `hist`. Delta p is NOT clean yet: the example deck starts from a uniform 10 MPa with
   gravity (non-equilibrium) and loose solver tolerances, so injection minus baseline is dominated by relaxation noise (+-4 kPa).
   Needed for a real test: hydrostatic initial state (steady pre-run + restart, or no gravity), tight tolerances, fixed time steps,
   wellbore storage, tunnel as a fixed-pressure zone, interval nodes from borehole geometry.

## Resources
2 cores, 7 GB RAM here: fine for toy networks, too small for an ISC-scale mesh (expect 1e5-1e6 nodes).
