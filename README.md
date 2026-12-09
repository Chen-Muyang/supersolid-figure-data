# Supersolid figure reproduction

These are the data and Python scripts used in this reproduction of *Excitonic Supersolidity Driven by Quantum Geometry*. The scripts draw the five main-text figures and eight supplemental figures.

With Python 3.12, run:

```bash
python -m pip install -r requirements.txt
python make_all.py
```

The PDFs appear in `output/`. To draw selected figures, run, for example, `python make_all.py Fig2 FigS1`. Each figure has its own directory under `main/` or `SM/`. Shared numerical records and HFB checkpoints are in `raw/`. Install Arial to match the manuscript typography.

The numerical model uses a double-gate intralayer potential proportional to `tanh(qD)/q` and an interlayer attraction with the additional factor `exp(-qd)`, with `D/a = 20`. Figure S1 follows the approved display at manuscript revision `c8f929e`; its figure folder documents the inputs for the displayed cells. Figure 1(a) uses the manuscript schematic.

The [calculation repository](https://github.com/Chen-Muyang/supersolid-data-generation) contains the data-generation scripts.
