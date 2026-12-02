# Molecular Link Capacity

This program answers one question:

> For each signalling chemical, how do the **bit error rate (BER)** and the
> **molecular link capacity** change with the **distance between the transmitter (Tx)
> and the receiver (Rx)**? How far can each chemical reach?

It simulates one hop (Tx → Rx) with the equations of the "Channel model" section of the proposal.

## How to run

### Requirements

- Python 3.9 or newer
- The packages in `requirements.txt`: NumPy, Matplotlib, and PyYAML

### 1. Get the code

```
git clone https://github.com/LaxmiChapagain/Molecular-Link-Capacity.git
cd Molecular-Link-Capacity
```

### 2. Create a virtual environment and install the packages (one time only)

macOS and Linux:

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Windows (PowerShell):

```
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

The folder `.venv` is not in the repository (see `.gitignore`). Each user creates it on their own computer.

### 3. Run a simulation

Activate the virtual environment first (`source .venv/bin/activate`), then run:

```
python run_capacity.py                          # river, config.yaml, 40 m to 50 km
python run_capacity.py config_lab_tube.yaml     # laboratory tube, 10 cm to 10 m
python run_capacity.py path/to/my_config.yaml   # any other config file
```

Without an argument, the program uses `config.yaml`.

### 4. Read the output

- The terminal shows one table for each chemical (BER and capacity against distance) and the reach of each chemical.
- The CSV files and plots are saved in `results/<config name>/`, for example `results/config_lab_tube/`.
  The files are described in the section "Files" below.
- If `relay` or `relay_sweep` is enabled in the config, the program also writes the relay results (see the relay sections below).

To run a new case, copy a config file, change the values (see "What to change in a config file"), and run the program with the new file.
The results then go into a new folder with the name of the new config file.

## Files

| File | What it does |
|---|---|
| `config.yaml` | River hop, 40 m to 50 km. Every line has a comment. |
| `config_lab_tube.yaml` | Laboratory water tube, 0.1 m to 10 m. Channel values from the testbed in [20]. |
| `channel_model.py` | The model: transport, sensor, detection, BER, capacity |
| `run_capacity.py` | Reads a config, runs all cases, prints a table, saves the results |
| `results/<config name>/results.csv` | One row for each chemical and distance |
| `results/<config name>/capacity_vs_distance.png` | BER and capacity against distance, one line for each chemical |

Each config file writes its results into its own folder, so the runs do not overwrite each other.
Both config files use metres, bit per second, and the same x-axis and BER-axis ranges.
The capacity axis is set separately: 0 to 1.2 bit/s for the tube and automatic for the river,
because the river capacity is about 500 times smaller.

## Which config to use: river or laboratory tube?

The model is valid only when the flow dominates over diffusion, that is, when the Péclet number
Pe = u·r/D ≥ 1, or r ≥ D/u.

| Channel | u | D | Model valid from | Use for |
|---|---|---|---|---|
| River (`config.yaml`) | 0.5 m/s | 20 m²/s | 40 m | 40 m to tens of km |
| Laboratory tube (`config_lab_tube.yaml`) | 0.33 m/s | 0.025 m²/s | 7.6 cm | cm to about 10 m |

For this reason, you cannot use river values for distances in cm. Below 40 m, Pe is less than 1.
In addition, within a few metres the chemical is not yet mixed over the river cross-section.
The table marks rows with Pe < 1 with `* Pe < 1, model not valid`.

## What to change in a config file

| Setting | Meaning |
|---|---|
| `title` | Title printed on the plot |
| `river` | Flow speed `u` (m/s), dispersion `D` (m²/s), and cross-section `A` (m²). These are the same for all chemicals. |
| `distance_unit` | `cm`, `m`, or `km`. Applies to `distances` and `reach_search_max`. |
| `distances` | Tx–Rx separations for the table and the plot |
| `target_ber`, `reach_search_max` | The reach is the longest distance at which BER ≤ target |
| `capacity_per` | `second`, `minute`, `hour`, or `day`: the unit of the capacity in the table and the plot. Both configs use `second`. |
| `x_range` | Range of the Tx–Rx separation axis, in `distance_unit`. Both configs: 0.05 m to 100 000 m. |
| `ber_range` | Range of the BER axis (log). Both configs: 10⁻¹¹ to 1. |
| `capacity_range`, `capacity_log_scale` | Range of the capacity axis, in bit per `capacity_per`. Tube: `[0, 1.2]`. River: `null` (automatic). Set `capacity_log_scale: true` (and a range above 0, for example `[1.0e-6, 2]`) for a log axis. |
| `ber_plot_floor` | BER values below this value are drawn at this value, because a log axis cannot show 0. |
| `bit_interval_factor` | Bit interval `Tb` = factor × pulse width. A smaller factor sends faster but gives more overlap between pulses. |
| `number_of_bits`, `random_seed` | Simulation size and repeatability |
| `chemicals` | One block for each chemical: release mass `Q` (g), loss rate `λ` (1/s), sensor gain `g` (V per g/m³), and sensor noise `σ_w` (V). Copy a block to add a chemical. |

Each chemical has a `source` line. It gives the reference, or says ASSUMED.

## How the program works (`channel_model.py`)

The program runs these steps for each chemical and each distance (function `simulate_link`):

| Step | Equation | Function |
|---|---|---|
| 1. Pulse shape at the receiver (Rx): arrival time, width (FWHM), peak | (2), (3) | `concentration_at_relay`, `pulse_shape` |
| 2. Random bits; the pulses of all bits add up, so earlier bits leak into later samples (ISI) | (6) | `concentration_at_sampling_times` |
| 3. Sensor output `y = g·c + noise` | (4) with τ = 0 | `sensor_output` |
| 4. Decision: bit 1 if `y > γ`, where γ = half of one pulse | (7) | `detection_threshold`, `detect_bits` |
| 5. BER and capacity `C = max I(X;Y)` | (8) | `error_probabilities`, `binary_channel_capacity` |

Notes:

- All calculations use metres and seconds. The units in the config are converted in `run_capacity.py` only.
- The receiver (Rx) reads its sensor only once per bit, at `k·Tb + t_arrival`. For this reason,
  the program computes the concentration only at these times.
- **BER**: this is the error probability averaged over the Gaussian noise for the simulated bits.
  It gives smooth values, also when the BER is far too small to count errors.
  The CSV also contains `ber_counted`, which is errors / bits (Eq. 8).
- **Capacity**: given in bit/use (0–1). Bit per second (or the unit you choose) = bit/use ÷ `Tb`.
- **Reach**: the program searches from the distance where Pe = 1 (`D/u`) up to `reach_search_max`.

## Where the chemical values come from

| Chemical | Sensor gain `g` | Sensor noise `σ_w` |
|---|---|---|
| Salt | 0.048 V per g/L, measured in [19] | 1 mV (variance 10⁻⁶ V²), measured in [19] |
| Rhodamine WT | 1 (output in concentration units) | Detection limit 0.013 µg/L [18] ÷ 3 (assumed) |
| Acid (HCl) | 3.2 mV per g/m³, derived as described below | 0.59 mV = 0.01 pH meter resolution (assumed) |
| Ink | 0.38 relative intensity per g/m³, derived as described below | 0.1 % of the light intensity (assumed) |

The papers on acid/base [11] and ink [21] do not report an absolute gain or noise.
Their values are therefore derived from standard physics, with typical values. Each step is written in the config files:

- **Acid:** The pH probe gives 59 mV per pH unit (Nernst slope). The probe is linear in pH [11].
  The water buffers the added acid, with an assumed buffer capacity of 0.5 mmol/L per pH,
  so 1 g/m³ of HCl changes the pH by 0.055.
  This gain is valid only for small pH changes (below about 0.5 pH).
- **Ink:** The Beer–Lambert law is used, as in [21]. The absorptivity of the blue dye Brilliant Blue FCF
  (0.164 L/(mg·cm)) is taken as a typical ink dye, with a 1 cm optical path.
  This gain is valid only while the absorbance stays below about 0.5.
- **Release mass Q:** the same for all chemicals, so that only the sensor differs:
  500 g per bit in the river and 0.1 mg per bit in the laboratory tube (assumed).

With the same Q, rhodamine WT reaches concentrations far above its usual working range:
about 4 mg/L at 10 cm in the tube and about 0.2 mg/L at 100 m in the river, whereas tracer studies
recommend at most 10 µg/L in rivers [18]. In practice, a smaller rhodamine release would be used.

## Example results

The release mass is the same for all chemicals: 500 g per bit in the river and 0.1 mg per bit in the tube.
The river values and the sensor values for acid, ink, and rhodamine WT are **assumed**.
These results show the method, not measured performance.

**Laboratory tube** (`config_lab_tube.yaml`; u = 0.33 m/s, D = 0.025 m²/s, 1 cm tube):

- **Rhodamine WT and ink**: no errors up to 10 m. The capacity falls from ≈ 1.14 bit/s at 10 cm to ≈ 0.11 bit/s at 10 m.
- **Acid**: BER ≤ 10⁻³ up to ≈ 60 cm. The BER rises to ≈ 0.13 at 10 m.
- **Salt**: BER ≈ 0.5 at every distance, so there is no link.

**River** (`config.yaml`; u = 0.5 m/s, D = 20 m²/s, A = 10 m²):

- **Rhodamine WT**: no errors up to 50 km. The capacity falls from ≈ 2.4 × 10⁻³ bit/s at 100 m to ≈ 1.1 × 10⁻⁴ bit/s at 50 km
  (205 and 9 bit/day).
- **Ink**: reach ≈ 15 km at BER ≤ 10⁻³, with the same capacity as rhodamine WT up to that distance.
- **Acid**: BER ≥ 0.28 (best at 100 m), so there is no reliable link. River water buffers the acid.
- **Salt**: BER ≈ 0.5 at every distance, so there is no link.

A river link is about 500 times slower than the laboratory tube, because the pulse is minutes wide instead of about 1 s.
For this reason, the river figure has its own capacity axis.

The river distances start at 40 m: below D/u = 40 m the Péclet number is below 1, and the model is not valid.

The capacity of a working link is the same for all chemicals, because it is set by the spreading
of the pulse in the water. The chemical (with its sensor) decides only whether the link works at a given distance.

## One relay between Tx and Rx (`relay` setting)

With `relay: enabled: true` (set in `config.yaml`), the program also simulates
**Tx → relay → Rx** for each chemical, with the relay in the middle.

- **Same chemical** on both hops, with the same release mass Q.
- Each hop has length L/2 and is simulated with the single-hop model (the same as the main plot at L/2).
- **Decode-and-forward:** the relay decides each bit and re-releases it. A wrong decision at the relay is passed on.
  End-to-end error matrix = (hop matrix)², so BER ≈ 2 × BER of one hop.
- **Pipeline:** the bit interval is that of one hop (L/2), so the capacity rises by up to √2.
- **Optimistic assumption:** the Tx pulse that continues past the relay is not counted at the Rx.
- Separations where a hop would be shorter than D/u (Pe < 1) are skipped (here: 40 m).

Output: `results/config/results_relay.csv` and `results/config/capacity_vs_distance_relay.png`
(solid lines and filled markers = no relay; dashed lines and open markers = one relay).

Result (river, Q = 500 g):
- **Ink:** BER at 20 km falls from 3.1 × 10⁻³ to 2.6 × 10⁻⁴, and the reach at BER ≤ 10⁻³ grows from ≈ 15 km to between 20 km and 50 km
  (roughly twice; the exact value is not searched for the relay case).
- **Rhodamine WT and ink:** the capacity rises by √2. For example, at 1 km it rises from 7.5 × 10⁻⁴ to 1.06 × 10⁻³ bit/s.
- **Salt and acid:** no improvement. Their signal is too weak even over L/2, and for acid the relay makes the BER slightly worse
  (two weak hops instead of one).

## More relays for a fixed Tx–Rx separation (`relay_sweep` setting)

With `relay_sweep: enabled: true` (set in `config.yaml`), the Tx–Rx separation is fixed
(`tx_rx_separation`, here 20 km) and the number of equally spaced relays is increased
(`numbers_of_relays`, here 0 to 10). Same assumptions as the one-relay case.
With N relays there are N + 1 hops of length L/(N + 1).

Output: `results/config/results_relay_sweep.csv` and `results/config/capacity_vs_relays.png`.

Result (river, 20 km, Q = 500 g):
- **Rhodamine WT and ink:** capacity grows as √(N + 1), from ≈ 1.7 × 10⁻⁴ bit/s (no relay) to ≈ 5.6 × 10⁻⁴ bit/s
  (10 relays, ≈ 3.3 times).
- **Ink:** BER falls by about 10 times per added relay, from 3.1 × 10⁻³ to below 10⁻¹⁰ with 8 relays.
- **Salt and acid:** BER stays ≈ 0.5 for any number of relays; more hops do not help a receiver that is too weak.

## Not included yet (ideas for phase 2)

- The Tx pulse that continues past a relay (now not counted at the Rx)
- Sensor response and recovery time τ (Eq. 4); τ = 0 now
- Changing natural background and background noise (`c_b`)
- Several chemicals in parallel with cross-sensitivity (Eq. 5)
- Measured sensor gain and noise for acid/base and ink, to replace the derived values
- Base as a second symbol for the pH channel, and turbidity as background for ink
- Toxicity check: peak concentration against a safe limit
