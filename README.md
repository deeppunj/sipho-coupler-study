git # SiN edge-coupler study: from mode design to assembly yield

[![tests](https://github.com/deeppunj/sipho-coupler-study/actions/workflows/tests.yml/badge.svg)](https://github.com/deeppunj/sipho-coupler-study/actions/workflows/tests.yml)

![Chip-to-chip tolerance](figures/3_chip_to_chip_tolerance.png)

A small, self-contained Python study of a **SiN inverse-taper edge coupler** for fibre-to-chip and
chip-to-chip (optical interposer / flip-chip) coupling at 1550 nm. It runs the chain from design to
packaging: **mode design → coupling to fibre → misalignment and gap tolerance → assembly yield → process window → test-chip DOE layout.**

Written as a quick, transparent starting point. It does not replace RSoft, Lumerical or PhotonDesign.

## What it does

| Step | Script | Output |
|---|---|---|
| FD mode solver (scalar), checked against the exact slab solution (error 2e-5 in n_eff) | `modesolver.py` | console |
| Tip-width sweep: n_eff, mode-field diameter, coupling to SMF-28 and UHNA7 | `coupler_study.py` | `figures/1_tip_sweep.png` |
| Chip-to-chip misalignment map and gap loss (air vs index-matched fill, angular-spectrum propagation) | `coupler_study.py` | `figures/3_chip_to_chip_tolerance.png` |
| Monte Carlo assembly yield vs bonder placement accuracy | `coupler_study.py` | `figures/4_assembly_yield.png` |
| Gaussian-process surrogate over (tip width, SiN thickness) + process-variation Monte Carlo | `coupler_study.py` | `figures/5_process_window.png` |
| Test-chip DOE: tip sweep, taper-length sweep, designed lateral offsets, 127 µm pitch | `layout_doe.py` | `layout/doe_chip.gds`, preview, table |
| Expanded-beam micro-optic relay (SMF-28 → chip): Gaussian mode matching + **Optiland** real-ray check of spherical vs conic lens | `microoptic_coupling.py` | `figures/6_…`, `figures/7_optiland_relay_layout.png` |
| Small photonic circuit with a foundry design kit: edge coupler, Mach-Zehnder interferometer, edge coupler | `pic_flow/` | `figures/taper_study.png`, `figures/circuit_spectrum.png` |

## Key results (SiN 300 nm, n = 1.98, SiO2 cladding, TE, 1550 nm)

- **Tip width controls mode size:** about 4 µm MFD at a 250 nm tip, and 8.6 µm at 150 nm.
- **Fibre coupling:** best match to UHNA7 is **0.43 dB at a 250 nm tip**. SMF-28 needs a tip of ≤150 nm (0.37 dB in this model, but that is optimistic near cut-off).
- **Chip-to-chip (250 nm tips facing):** the 1 dB misalignment radius is about 0.7 µm. Gap loss at 5 µm is 1.7 dB in air and 1.25 dB with an index-matched fill.
- **Assembly yield at a 1 dB spec:** 96 % at σ = 0.25 µm, 56 % at σ = 0.5 µm and 19 % at σ = 1 µm.
  → Passive flip-chip placement at ±1 µm is not enough for small modes. You need either **mode expansion** (smaller tip or a multi-layer taper), **self-alignment** (stops, solder reflow) or **active alignment**.
- **Process window:** with tip σ = 15 nm and thickness σ = 3 %, UHNA7 loss is 0.48 dB on average and 0.67 dB at P95. The GP surrogate (built from 18 solver runs) has a leave-one-out RMSE of 0.007 dB.
- **Note:** the misalignment loss is about 2× what a Gaussian with the same second-moment MFD would predict. The real mode has a sharp peak and wide tails, so a Gaussian fit overstates the tolerance.

## Micro-optic option (Optiland)

Butt coupling is limited by sub-µm alignment. A two-lens expanded-beam relay matches the SMF-28 mode (10.4 µm) to the chip mode (≈4 µm, m = 0.38, f1 = 1 mm, f2 = 0.38 mm). At the mating interface, the 1 dB lateral tolerance grows from about **1 µm to 46 µm**. The price is a tight angular tolerance of **2.5 mrad**. Optiland traces real rays through the relay. The paraxial magnification is −0.383, which matches the target. At the chip-side NA of about 0.25, a **spherical** focusing lens gives a **21.7 µm RMS spot**, far larger than the 2 µm chip mode. A **conic** surface (k = −1/n²) brings it to **2.9 µm**, 7× better. Expanded-beam coupling at this NA therefore needs aspheric or GRIN micro-optics. Caveat: the RMS spot weights all rays equally, out to 1.5× the 1/e² cone, so it overstates the effect of the edge rays. The proper single-mode measure is the Gaussian-weighted wavefront error converted into a coupling loss. That is the next step.

## From coupler to circuit (`pic_flow/`)

![Simulated circuit output](figures/circuit_spectrum.png)

An edge coupler is placed on both ends of a Mach-Zehnder interferometer, using **gdsfactory** and the open **CORNERSTONE SiN 300 nm** design kit (`cspdk`). **SAX** then simulates the whole circuit.

| File | What it does |
|---|---|
| `taper.py` | Compares coupler shapes with eigenmode expansion (EME) and picks one that obeys the foundry rule |
| `edge_coupler.py` | The coupler as a reusable part: 280 nm tip, 350 nm after 20 µm, 1.2 µm at 100 µm |
| `circuit.py` | Connects coupler, interferometer (from the kit, one arm 100 µm longer) and coupler |
| `simulate.py` | Simulates 1530 to 1570 nm and compares the peak spacing with the formula |

- **Peak spacing:** 12.06 and 12.25 nm in the simulation, 12.21 nm from λ² / (n_g ΔL).
- **Best transmission:** −1.73 dB from fibre to fibre, of which 1.04 dB comes from the two couplers.

### Why the coupler was redesigned

Version 1 was a single straight taper. The CORNERSTONE guidelines allow strips narrower than 350 nm only up to 20 µm long, and that taper stayed below 350 nm for 31.6 µm. Version 1 also left out the loss along the taper.

`taper.py` calculates that loss and compares shapes that obey the rule. They reach 350 nm within the allowed 20 µm and then widen to 1.2 µm.

![Coupler loss for different tips and lengths](figures/taper_study.png)

| | Version 1 | Version 2 |
|---|---|---|
| Shape | One straight taper | Two sections, 20 + 80 µm |
| Tip width | 250 nm | 280 nm |
| Length | 300 µm | 100 µm |
| Length below 350 nm (limit 20 µm) | 31.6 µm | 20 µm |
| Fibre loss + taper loss, per coupler | 0.60 dB | 0.52 dB |
| Circuit, fibre to fibre, taper loss included | −1.89 dB | −1.73 dB |

The first version of the simulation reported −1.55 dB, because it left out the taper loss. Both versions are in the commit history.

## Limitations

- Scalar mode solver, with no polarisation or full-vector effects and no Fresnel reflection. Values near cut-off (tips under 170 nm) are window-limited.
- The circuit uses one fixed loss for the edge coupler at every wavelength. It has been laid out and simulated, not fabricated.
- The EME calculation in `taper.py` is scalar and assumes smooth walls, no reflections and thick glass on all sides. The real chip has only about 2 µm of glass on top, so the real loss can be higher.
- No substrate leakage or facet roughness are modelled. A next step is a full-vector EME or FDTD check in Lumerical, femwell or Tidy3D.
- Only the narrow-strip rule was checked by calculation. No full design rule check (DRC) has been run on the layout.
- The process-variation numbers are illustrative assumptions, not foundry data.

## Run

Python 3.10 or newer.

```bash
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
pytest -v                       # physics checks against analytic results, ~10 s
python modesolver.py            # slab validation
python coupler_study.py         # ~6 min on a laptop
python layout_doe.py            # GDS + preview
python microoptic_coupling.py   # expanded-beam relay, Optiland ray trace
```

The circuit in `pic_flow/` needs Python 3.12 and its own packages, listed in `pyproject.toml`. With [uv](https://docs.astral.sh/uv/):

```bash
uv sync                                       # creates .venv with the exact versions from uv.lock
.venv/bin/python pic_flow/taper.py            # writes figures/taper_study.png, ~1 min
.venv/bin/python pic_flow/edge_coupler.py     # writes build/edge_coupler.gds
.venv/bin/python pic_flow/circuit.py          # writes build/circuit.gds
.venv/bin/python pic_flow/simulate.py         # writes figures/circuit_spectrum.png
```

The tests compare the code with known results: the exact slab mode, Gaussian overlap under offset and size mismatch, power conservation and Gaussian gap loss in propagation, and a 32-row DOE. GitHub Actions runs them, plus the layout and Optiland scripts, on Python 3.10 and 3.12 at every push.

## Next steps

A full design rule check of the circuit, a full-vector check in femwell or Lumerical MODE, polarisation dependence, a SiN/Si
bilayer transition, then fabricate and measure the DOE to calibrate the tolerance model.

## License

MIT, see `LICENSE`.
