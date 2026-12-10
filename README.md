# Supersolid figure reproduction

The data and Python scripts in this repository generate Figures 1–5 and S1–S8 of *Excitonic Supersolidity Driven by Quantum Geometry*.

With Python 3.12, run:

```bash
python -m pip install -r requirements.txt
python make_all.py
```

The PDFs appear in `output/`. To draw selected figures, run, for example, `python make_all.py Fig2 FigS1`. Each figure has its own directory under `main/` or `SM/`. Shared numerical records and HFB checkpoints are in `raw/`. Install Arial to match the manuscript typography.

The numerical model uses a double-gate intralayer potential proportional to `tanh(qD)/q` and an interlayer attraction with the additional factor `exp(-qd)`, with `D/a = 20`.

The phase maps retain the displayed branches and fillings used in the manuscript. The [Fig. 1 notes](main/Fig1_setup/README.md) identify the cells where the screened energy ranking differs from the displayed class. The [Fig. S1 notes](SM/FigS1_phase_atlas/README.md) give the signed energy margins, stiffness convention, and sampled Hessian checks for the 60 displayed supersolid branches.
