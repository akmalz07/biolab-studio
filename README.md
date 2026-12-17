# BioLab Studio

An interactive **Bioinformatics & Computational Biology Studio** pairing a **tested Python/NumPy scientific library** with a **zero-build browser Web Studio**.

## Modules Included

### 1. DNA Sequence Alignment Visualizer (`Needleman-Wunsch` & `Smith-Waterman`)
- Exact **Needleman-Wunsch (Global)** and **Smith-Waterman (Local)** dynamic programming alignment with tunable Match, Mismatch, and Gap penalties.
- Interactive **DP Scoring Matrix Heatmap** with directional traceback arrows (`↖`, `↑`, `←`), animated optimal traceback, and click-to-inspect Bellman recurrence breakdown for any cell $(i, j)$.
- Curated biological presets: **Hemoglobin HBB (Normal vs. Sickle-Cell Glu6Val)**, **Conserved Promoter Motif**, **SARS-CoV-2 Deletion Indel**, and **Human vs. Mouse Insulin**.

### 2. Epidemic SEIR & Clinical Intervention Simulator
- Exact 4th-order Runge-Kutta (**RK4**) ODE solver for the Susceptible–Exposed–Infectious–Recovered (**SEIR**) compartmental model.
- Interactive controls for Basic Reproduction Number ($R_0$), Incubation Period, Infectious Period, **Vaccination Coverage**, **Social Distancing / Masking**, and **Hospital ICU Capacity**.
- Live metrics: Effective $R_e$, Herd Immunity Threshold $p_c = 1 - 1/R_0$, Peak Infectious %, Attack Rate, and real-time ICU Overload alerts paired with a **160-agent 2D Spatial Transmission Simulation**.

### 3. Interactive Gene, Mutation & Protein Explorer
- Live Central Dogma pipeline: **DNA (`5'→3'`) → Complement (`3'→5'`) → mRNA → Amino Acid Polypeptide Chain**.
- Click any nucleotide tile to introduce point mutations and immediately classify clinical impact (**Silent / Synonymous**, **Missense** with physicochemical shift, or **Nonsense / Premature Stop**), with presets for **HBB (Sickle-Cell)**, **TP53 (R175H)**, **INS (Insulin)**, and **GFP (SYG Chromophore)**.
- Live **GC%**, melting temperature ($T_m$), molecular weight (kDa), sliding-window **Kyte-Doolittle Hydropathy Profile**, and a **2D Hydrophobic–Polar Folding Preview**.

---

## Quickstart

### Launch the Interactive Web Studio
```bash
python app.py
```
Open **http://127.0.0.1:8081** in your browser.

### Run the Python/NumPy CLI Demo
```bash
python -m bio_lab.cli
```

### Run Unit & Integration Tests
```bash
python -m unittest discover -s tests -v
```
