<img src="docs/assets/banner.svg" alt="Transmission loss between two chambers. UME 672 Noise, Vibration and Harshness project, 2-D FDTD in MATLAB." width="100%">

This is our course project for **UME 672 Noise, Vibration and Harshness**. It simulates the two-room laboratory test used to measure the sound transmission loss (TL) of a board (ASTM E90). We wrote a two-dimensional acoustic solver from scratch in MATLAB. It shows how sound spreads in a closed chamber, then measures how much a board between two chambers blocks.

**[Project page](https://devanshkaushal.github.io/nvh-transmission-loss-fdtd/)** · **[Report (PDF)](docs/files/UME672_NVH_Project_Report.pdf)** · **[Slides (PDF)](docs/files/UME672_NVH_TL_Presentation.pdf)** · **[Viva Q&A (PDF)](docs/files/UME672_Viva_Questions.pdf)**

<img src="docs/assets/results.svg" alt="TL of 12 mm plywood: 35.6 dB at 1 kHz, 41.2 dB at 2 kHz, 49.1 dB at 5 kHz, within 1 dB of the mass law." width="100%">

## Team

| | Role |
|---|---|
| **Devansh Kaushal** | Project Lead |
| **Pavit Dhiman** | Project Coordinator |
| **Noor Matharu** | Team Member |
| **Abhijit Singh** | Team Member |
| **Dr. Ashish Purohit** | Faculty guide |

## The problem

| Case | Set-up | Output |
|---|---|---|
| **1. Single chamber** | 2 m × 2 m room, 1 kHz point source, absorbing vs reflecting walls | Time signal, FFT, SPL, field snapshots |
| **2. Two chambers** | Source and receiving rooms, two point sources, board in a 0.5 m opening of the partition | SPL in both rooms, TL at 1, 2 and 5 kHz, frequency vs TL |

<img src="docs/assets/figures/c2_domain.png" alt="Case 2 domain: receiving room, partition with the board, source room with two point sources and two 42-microphone arrays" width="100%">

## How it works

The solver integrates the linearised Euler equations on a staggered (Yee) grid. Combined, they are the 2-D wave equation:

```
∂p/∂t = −ρc² ∇·u        ∂u/∂t = −∇p / ρ        ⇒   ∂²p/∂t² = c² ∇²p
```

| Part | Model |
|---|---|
| **Grid** | 5 mm cells (14 per wavelength at 5 kHz), Δt = 7.2 µs, Courant number 0.7 × 1/√2 |
| **Reflecting walls** | Normal velocity forced to zero, u·n = 0 |
| **Absorbing walls** | Split-field perfectly matched layer (PML), 25–30 cells, cubic grading |
| **Board** | Limp mass on one column of velocity faces: ρ_eff = ρ + m″/Δx |
| **SPL** | Energy average over 42 microphones per room, steady-state window only |
| **TL** | TL = NR(board) − NR(open opening). The open-opening run is the τ = 1 reference |

## Results

**Case 1.** Absorbing walls let the waves leave cleanly. Rigid walls build a standing-wave field that is about 8 dB louder (105.1 dB vs 113.5 dB at the microphone) and varies by 13 dB from place to place.

<img src="docs/assets/figures/c1_snaps_reflecting.png" alt="Case 1 pressure field with reflecting walls at six time instants" width="100%">

**Case 2.** For 12 mm plywood (m″ = 7.2 kg/m²), TL rises about 6 dB per octave and stays within 1 dB of the normal-incidence mass law.

| f (Hz) | L₁ source room (dB) | L₂ receiving room (dB) | TL (dB) | τ | Mass law (dB) |
|---:|---:|---:|---:|---:|---:|
| 1000 | 101.7 | 59.2 | **35.6** | 2.7 × 10⁻⁴ | 34.7 |
| 2000 | 105.3 | 54.3 | **41.2** | 7.6 × 10⁻⁵ | 40.7 |
| 5000 | 109.5 | 51.2 | **49.1** | 1.2 × 10⁻⁵ | 48.7 |

<img src="docs/assets/figures/c2_TL_freq.png" alt="Frequency vs TL for 12 mm plywood compared with the mass law" width="80%">

<img src="docs/assets/figures/slide_snaps_1000.png" alt="Case 2 sound field at 5, 8, 12 and 20 ms, 1 kHz" width="100%">

**Board materials.** Below coincidence only surface mass matters. 18 mm MDF blocks the most sound and 2 mm aluminium the least.

<img src="docs/assets/figures/c2_TL_materials.png" alt="Simulated TL of plywood, MDF, acrylic, aluminium and GFRP at 1, 2 and 5 kHz" width="80%">

The limp-mass model cannot show the **coincidence dip**: real 12 mm plywood has f_c ≈ 1.4 kHz. A bending-plate board model is the next step. The report covers this and the other limitations.

## Run it

**MATLAB** (R2016b or newer; also runs in GNU Octave):

```matlab
cd matlab
main_NVH_project      % menu: 1 Case 1 · 2 Case 2 quick · 3 full sweep · 4 live animation · 5 mass law
```

For a live demo, run option 4 (the wave crossing the board), then 1, then 2. Option 2 prints the TL table above.

**Python twin** (same algorithm, used to make the figures in this repo):

```bash
cd python
pip install -r requirements.txt
python run_all.py        # all simulations, about 10 min on 2 cores
python make_figs.py      # writes docs/assets/figures/
```

## Repository

```
matlab/      MATLAB solver, Case 1 and Case 2 scripts, materials, mass law, helpers
python/      Python twin of the solver and the figure scripts
docs/assets/ banner, result cards and all figures
docs/        project page (GitHub Pages), report, slides and viva PDFs
```

## References

1. ASTM E90, *Laboratory Measurement of Airborne Sound Transmission Loss of Building Partitions and Elements*.
2. K. S. Yee (1966), IEEE Trans. Antennas Propag. 14(3), 302–307.
3. J.-P. Berenger (1994), *A perfectly matched layer for the absorption of electromagnetic waves*, J. Comput. Phys. 114, 185–200.
4. F. Fahy and P. Gardonio, *Sound and Structural Vibration*, 2nd ed., Academic Press.

## License

MIT. See [LICENSE](LICENSE).

---

Made by **Devansh Kaushal**, **Pavit Dhiman**, **Abhijit Singh**  and **Noor Matharu** for UME 672, under **Dr. Ashish Purohit**.
