"""
run_capacity.py
===============

Answers one question:

    For each chemical, how do the BER and the molecular link capacity change
    with the distance between the transmitter (Tx) and the relay?
    How far can each chemical reach?

How to run:
    .venv/bin/python run_capacity.py                          # river, reads config.yaml
    .venv/bin/python run_capacity.py config_lab_tube.yaml     # laboratory tube, cm to m

Output (folder results/<name of the config file>/):
    results.csv              one row per chemical and distance
    capacity_vs_distance.png BER and capacity against distance, one line per chemical
"""

import csv
import os
import sys
from dataclasses import asdict

import numpy as np
import yaml

from channel_model import Chemical, River, simulate_link, simulate_relay_link

HERE = os.path.dirname(os.path.abspath(__file__))

# Units that may be used in the config file
METRES_PER = {"cm": 0.01, "m": 1.0, "km": 1000.0}
SECONDS_PER = {"second": 1.0, "minute": 60.0, "hour": 3600.0, "day": 86400.0}


# =============================================================================
# 1. Read the configuration
# =============================================================================
def read_config(path):
    with open(path) as f:
        cfg = yaml.safe_load(f)

    if cfg["distance_unit"] not in METRES_PER:
        raise ValueError(f"distance_unit must be one of {list(METRES_PER)}")
    if cfg["capacity_per"] not in SECONDS_PER:
        raise ValueError(f"capacity_per must be one of {list(SECONDS_PER)}")

    river = River(
        flow_speed=cfg["river"]["flow_speed_m_per_s"],
        dispersion=cfg["river"]["dispersion_m2_per_s"],
        cross_section=cfg["river"]["cross_section_m2"],
    )
    chemicals = [
        Chemical(
            name=c["name"],
            release_mass=c["release_mass_g"],
            loss_rate=c["loss_rate_per_s"],
            sensor_gain=c["sensor_gain_V_per_g_m3"],
            sensor_noise_std=c["sensor_noise_std_V"],
        )
        for c in cfg["chemicals"]
    ]
    return cfg, river, chemicals


# =============================================================================
# 2. Unit helpers (all calculations use metres and seconds)
# =============================================================================
def to_metres(value, cfg):
    return value * METRES_PER[cfg["distance_unit"]]


def from_metres(value_m, cfg):
    return value_m / METRES_PER[cfg["distance_unit"]]


def capacity_in_chosen_unit(result, cfg):
    """Capacity in bit per second / minute / hour / day, as chosen in the config."""
    return result.capacity_bit_per_s * SECONDS_PER[cfg["capacity_per"]]


def readable_time(seconds):
    if seconds < 120:
        return f"{seconds:.2g} s" if seconds < 10 else f"{seconds:.0f} s"
    if seconds < 7200:
        return f"{seconds / 60:.1f} min"
    if seconds < 172800:
        return f"{seconds / 3600:.1f} h"
    return f"{seconds / 86400:.1f} d"


# =============================================================================
# 3. Maximum reach of one chemical
# =============================================================================
def shortest_valid_distance(river):
    """The model (Eq. 3) assumes that the flow dominates (Peclet number >= 1).
    Pe = u r / D >= 1  ->  r >= D / u   (in metres)."""
    return river.dispersion / river.flow_speed


def find_reach(chem, river, cfg):
    """Longest distance (in metres) at which the BER is at or below the target.

    Distances are tested on a fine logarithmic grid from the shortest valid
    distance (Pe = 1) up to reach_search_max.
    Returns (result at the reach or None, True if the search limit was hit).
    """
    start = shortest_valid_distance(river)
    stop = to_metres(cfg["reach_search_max"], cfg)
    if stop <= start:
        return None, False
    grid = np.geomspace(start, stop, 60)
    reach = None
    for d in grid:
        r = simulate_link(chem, river, d, cfg["bit_interval_factor"],
                          cfg["number_of_bits"], cfg["random_seed"])
        if r.ber <= cfg["target_ber"]:
            reach = r
    hit_limit = reach is not None and reach.distance_m >= grid[-1]
    return reach, hit_limit


# =============================================================================
# 4. Output
# =============================================================================
def print_table(chem_name, rows, cfg):
    unit, per = cfg["distance_unit"], cfg["capacity_per"]
    print(f"\n{chem_name}")
    print(f"  {'distance':>9} {'arrival':>9} {'pulse width':>11} {'SNR':>9} "
          f"{'BER':>9} {'capacity':>11} {'capacity':>13}")
    print(f"  {'(' + unit + ')':>9} {'':>9} {'(FWHM)':>11} {'(peak)':>9} "
          f"{'':>9} {'(bit/use)':>11} {'(bit/' + per + ')':>13}")
    for r in rows:
        flag = "  * Pe < 1, model not valid" if r.peclet_number < 1 else ""
        print(f"  {from_metres(r.distance_m, cfg):9.4g} {readable_time(r.arrival_time_s):>9} "
              f"{readable_time(r.pulse_width_s):>11} {r.snr_peak:9.3g} "
              f"{r.ber:9.2g} {r.capacity_bit_per_use:11.3f} "
              f"{capacity_in_chosen_unit(r, cfg):13.4g}{flag}")


def print_reach(reach_by_chem, river, cfg):
    unit, per = cfg["distance_unit"], cfg["capacity_per"]
    start = from_metres(shortest_valid_distance(river), cfg)
    print(f"\nMaximum reach at BER <= {cfg['target_ber']:g} "
          f"(searched from {start:.3g} {unit} to {cfg['reach_search_max']:g} {unit}):")
    for name, (reach, hit_limit) in reach_by_chem.items():
        if reach is None:
            print(f"  {name}: target BER not reached at any distance")
            continue
        d = from_metres(reach.distance_m, cfg)
        cap = capacity_in_chosen_unit(reach, cfg)
        prefix = "at least" if hit_limit else "about"
        note = " (search limit)" if hit_limit else ""
        print(f"  {name}: {prefix} {d:.3g} {unit}{note}; capacity there {cap:.3g} bit/{per}")


def save_csv(all_rows, cfg, path):
    unit, per = cfg["distance_unit"], cfg["capacity_per"]
    with open(path, "w", newline="") as f:
        fields = list(asdict(all_rows[0]).keys())
        extra = [f"distance_{unit}", f"capacity_bit_per_{per}"]
        writer = csv.DictWriter(f, fieldnames=fields + extra)
        writer.writeheader()
        for r in all_rows:
            row = asdict(r)
            row[f"distance_{unit}"] = from_metres(r.distance_m, cfg)
            row[f"capacity_bit_per_{per}"] = capacity_in_chosen_unit(r, cfg)
            writer.writerow(row)


def sci_text(value):
    """Number as plain text (e.g. 21, 0.18) or as matplotlib math (e.g. 4.3x10^-6)."""
    if 0.01 <= value < 1000:
        return f"{value:.2g}"
    exponent = int(np.floor(np.log10(value)))
    mantissa = value / 10 ** exponent
    return rf"${mantissa:.1f}\times10^{{{exponent}}}$"


def mark_values(ax, items, fontsize, log_axis):
    """Draw a horizontal dotted line at one value of each chemical and write the value on it.

    items: list of (y value, chemical short name, value text, colour).
    Chemicals with the same value share one line and one label.
    Labels are placed at different positions along the lines, so close lines stay readable.
    """
    from matplotlib.transforms import blended_transform_factory

    # Group chemicals that have the same value
    groups = {}
    for y, short, value_text, colour in items:
        g = groups.setdefault(value_text, {"y": y, "names": [], "colours": []})
        g["names"].append(short)
        g["colours"].append(colour)

    ymin, ymax = ax.get_ylim()
    if log_axis:
        def to_fraction(v):
            return (np.log10(v) - np.log10(ymin)) / (np.log10(ymax) - np.log10(ymin))
    else:
        def to_fraction(v):
            return (v - ymin) / (ymax - ymin)

    # x in axes fraction, y in data units
    mixed = blended_transform_factory(ax.transAxes, ax.transData)
    # Each label goes at the right end of its line. If a label is already on the
    # right close to this height, the new label goes at the left end instead.
    right_labels = []                                   # heights (axes fraction) used on the right
    ordered = sorted(groups.items(), key=lambda kv: -kv[1]["y"])
    for value_text, g in ordered:
        colour = g["colours"][0] if len(set(g["colours"])) == 1 else "black"
        ax.axhline(g["y"], color=colour, ls=":", lw=2.2, zorder=1)
        frac = to_fraction(g["y"])
        if any(abs(frac - f) < 0.1 for f in right_labels):
            x, ha = 0.02, "left"
        else:
            x, ha = 0.98, "right"
            right_labels.append(frac)
        ax.text(x, g["y"], f"{', '.join(g['names'])}: {value_text}",
                transform=mixed, fontsize=fontsize, color=colour,
                ha=ha, va="top" if frac > 0.9 else "bottom",
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.45))


def save_plot(results_by_chem, reach_by_chem, cfg, title, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    unit, per = cfg["distance_unit"], cfg["capacity_per"]
    # BER values below this floor are drawn ON the floor (log axis cannot show 0).
    ber_floor = cfg.get("ber_plot_floor", 1e-10)
    floor_exp = int(round(np.log10(ber_floor)))
    label_size, legend_size, tick_size, note_size = 24, 20, 20, 17

    # Two plots, one above the other
    fig, (ax_ber, ax_cap) = plt.subplots(2, 1, figsize=(10.5, 14.5))
    # A different marker and line style for each chemical, so overlapping lines stay visible
    markers = ["o", "s", "^", "D", "v", "P"]
    styles = ["-", "--", "-.", ":", "-", "--"]
    ber_notes, cap_notes = [], []
    for i, (name, rows) in enumerate(results_by_chem.items()):
        d = [from_metres(r.distance_m, cfg) for r in rows]
        ber = [max(r.ber, ber_floor) for r in rows]
        cap = [capacity_in_chosen_unit(r, cfg) for r in rows]
        look = dict(marker=markers[i % len(markers)], ls=styles[i % len(styles)],
                    lw=2.5, ms=11 - 1.5 * (i % 4), label=name)
        line, = ax_ber.plot(d, ber, **look)
        colour = line.get_color()
        ax_cap.plot(d, cap, color=colour, **look)

        short = name.split(" (")[0]
        # Minimum BER of this chemical (the best point of its line)
        k = int(np.argmin([r.ber for r in rows]))
        if rows[k].ber < ber_floor:
            ber_text = rf"min BER $< 10^{{{floor_exp}}}$"
        else:
            ber_text = f"min BER = {sci_text(rows[k].ber)}"
        ber_notes.append((ber[k], short, ber_text, colour))
        # Maximum capacity of this chemical
        k = int(np.argmax(cap))
        cap_notes.append((cap[k], short, f"max capacity = {cap[k]:.3g} bit/{per}", colour))

    # Axis ranges: taken from the config, so that several figures can share the same ranges
    ax_ber.set_yscale("log")
    ax_ber.set_ylim(*cfg.get("ber_range", [ber_floor / 10, 1]))
    if cfg.get("capacity_log_scale", False):
        ax_cap.set_yscale("log")
    if cfg.get("capacity_range"):              # null or missing = automatic range from 0
        ax_cap.set_ylim(*cfg["capacity_range"])
    else:
        ax_cap.set_ylim(bottom=0)
    if cfg.get("x_range"):
        for ax in (ax_ber, ax_cap):
            ax.set_xlim(*cfg["x_range"])

    ax_ber.set_ylabel("Bit error rate", fontsize=label_size)
    ax_cap.set_ylabel(f"Molecular link capacity (bit/{per})", fontsize=label_size)
    for ax in (ax_ber, ax_cap):
        ax.set_xscale("log")
        ax.set_xlabel(f"Tx–Rx separation ({unit})", fontsize=label_size)
        ax.tick_params(labelsize=tick_size)
        ax.grid(alpha=0.3)

    # One legend above both plots, so it never covers a curve
    handles, labels = ax_ber.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=1, fontsize=legend_size,
               frameon=False, handlelength=2.5)
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def save_relay_plot(direct_by_chem, relay_by_chem, n_relays, cfg, path):
    """BER and capacity against Tx-Rx separation: solid = no relay, dashed = with relay(s).

    One colour per chemical (same colours as the main figure).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    unit, per = cfg["distance_unit"], cfg["capacity_per"]
    ber_floor = cfg.get("ber_plot_floor", 1e-10)
    label_size, legend_size, tick_size = 24, 20, 20
    markers = ["o", "s", "^", "D", "v", "P"]

    fig, (ax_ber, ax_cap) = plt.subplots(2, 1, figsize=(10.5, 14.5))
    chem_handles = []
    for i, name in enumerate(direct_by_chem):
        colour = f"C{i}"
        for rows, ls, filled in ((direct_by_chem[name], "-", True), (relay_by_chem[name], "--", False)):
            if not rows:
                continue
            d = [from_metres(r.distance_m, cfg) for r in rows]
            look = dict(color=colour, ls=ls, lw=2.5, marker=markers[i % len(markers)], ms=10,
                        mfc=colour if filled else "white", mew=2)
            ax_ber.plot(d, [max(r.ber, ber_floor) for r in rows], **look)
            ax_cap.plot(d, [capacity_in_chosen_unit(r, cfg) for r in rows], **look)
        # Legend entry drawn exactly like the no-relay line of this chemical
        chem_handles.append(Line2D([], [], color=colour, ls="-", lw=2.5,
                                   marker=markers[i % len(markers)], ms=10, mfc=colour, mew=2,
                                   label=name))

    relay_text = "one relay" if n_relays == 1 else f"{n_relays} relays"
    style_handles = [Line2D([], [], color="black", ls="-", lw=2.5, marker="o", ms=10, label="no relay"),
                     Line2D([], [], color="black", ls="--", lw=2.5, marker="o", ms=10, mfc="white",
                            mew=2, label=f"{relay_text} (middle)")]

    ax_ber.set_yscale("log")
    ax_ber.set_ylim(*cfg.get("ber_range", [ber_floor / 10, 1]))
    if cfg.get("capacity_log_scale", False):
        ax_cap.set_yscale("log")
    if cfg.get("capacity_range"):
        ax_cap.set_ylim(*cfg["capacity_range"])
    else:
        ax_cap.set_ylim(bottom=0)
    if cfg.get("x_range"):
        for ax in (ax_ber, ax_cap):
            ax.set_xlim(*cfg["x_range"])

    ax_ber.set_ylabel("Bit error rate", fontsize=label_size)
    ax_cap.set_ylabel(f"Molecular link capacity (bit/{per})", fontsize=label_size)
    for ax in (ax_ber, ax_cap):
        ax.set_xscale("log")
        ax.set_xlabel(f"Tx–Rx separation ({unit})", fontsize=label_size)
        ax.tick_params(labelsize=tick_size)
        ax.grid(alpha=0.3)

    fig.legend(handles=chem_handles + style_handles, loc="upper center", ncol=1,
               fontsize=legend_size, frameon=False, handlelength=2.5)
    fig.tight_layout(rect=(0, 0, 1, 0.80))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def save_relay_sweep_plot(sweep_by_chem, cfg, separation_text, path):
    """BER and capacity against the number of relays, for a fixed Tx-Rx separation.

    Same colours, markers and line styles per chemical as the main figure.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    per = cfg["capacity_per"]
    ber_floor = cfg.get("ber_plot_floor", 1e-10)
    label_size, legend_size, tick_size = 24, 20, 20
    markers = ["o", "s", "^", "D", "v", "P"]
    styles = ["-", "--", "-.", ":", "-", "--"]

    fig, (ax_ber, ax_cap) = plt.subplots(2, 1, figsize=(10.5, 14.5))
    for i, (name, rows) in enumerate(sweep_by_chem.items()):
        n = [r.n_relays for r in rows]
        look = dict(marker=markers[i % len(markers)], ls=styles[i % len(styles)],
                    lw=2.5, ms=11 - 1.5 * (i % 4), label=name)
        line, = ax_ber.plot(n, [max(r.ber, ber_floor) for r in rows], **look)
        ax_cap.plot(n, [capacity_in_chosen_unit(r, cfg) for r in rows],
                    color=line.get_color(), **look)

    ax_ber.set_yscale("log")
    ax_ber.set_ylim(*cfg.get("ber_range", [ber_floor / 10, 1]))
    ax_cap.set_ylim(bottom=0)
    ax_ber.set_ylabel("Bit error rate", fontsize=label_size)
    ax_cap.set_ylabel(f"Molecular link capacity (bit/{per})", fontsize=label_size)
    for ax in (ax_ber, ax_cap):
        ax.set_xlabel(f"Number of relays (Tx–Rx separation {separation_text})", fontsize=label_size)
        ax.set_xticks(sorted({r.n_relays for rows in sweep_by_chem.values() for r in rows}))
        ax.tick_params(labelsize=tick_size)
        ax.grid(alpha=0.3)

    handles, labels = ax_ber.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=1, fontsize=legend_size,
               frameon=False, handlelength=2.5)
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(path, dpi=150)
    plt.close(fig)


# =============================================================================
# 5. Main program
# =============================================================================
def main():
    config_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "config.yaml")
    cfg, river, chemicals = read_config(config_path)

    config_name = os.path.splitext(os.path.basename(config_path))[0]
    out_dir = os.path.join(HERE, "results", config_name)
    os.makedirs(out_dir, exist_ok=True)

    title = cfg.get("title", config_name)
    print(f"{title}\nChannel: u = {river.flow_speed} m/s, D = {river.dispersion} m^2/s, "
          f"A = {river.cross_section} m^2;  Tb = {cfg['bit_interval_factor']} x pulse width")

    results_by_chem, reach_by_chem, all_rows = {}, {}, []
    for chem in chemicals:
        rows = [simulate_link(chem, river, to_metres(d, cfg), cfg["bit_interval_factor"],
                              cfg["number_of_bits"], cfg["random_seed"])
                for d in cfg["distances"]]
        print_table(chem.name, rows, cfg)
        results_by_chem[chem.name] = rows
        reach_by_chem[chem.name] = find_reach(chem, river, cfg)
        all_rows.extend(rows)

    print_reach(reach_by_chem, river, cfg)
    save_csv(all_rows, cfg, os.path.join(out_dir, "results.csv"))
    save_plot(results_by_chem, reach_by_chem, cfg, title,
              os.path.join(out_dir, "capacity_vs_distance.png"))
    print(f"\nSaved: results/{config_name}/results.csv and results/{config_name}/capacity_vs_distance.png")

    # --- Relay case: the same chemical on every hop, relays equally spaced ------------
    relay_cfg = cfg.get("relay", {}) or {}
    if relay_cfg.get("enabled", False):
        n_relays = int(relay_cfg.get("number_of_relays", 1))
        n_hops = n_relays + 1
        min_total = shortest_valid_distance(river) * n_hops   # every hop must have Pe >= 1
        print(f"\n=== {n_relays} relay(s), same chemical on every hop "
              f"(hop = Tx-Rx separation / {n_hops}) ===")
        relay_by_chem, relay_rows = {}, []
        for chem in chemicals:
            rows = [simulate_relay_link(chem, river, to_metres(d, cfg), n_relays,
                                        cfg["bit_interval_factor"], cfg["number_of_bits"],
                                        cfg["random_seed"])
                    for d in cfg["distances"] if to_metres(d, cfg) >= min_total]
            print_table(f"{chem.name}  [with {n_relays} relay(s)]", rows, cfg)
            relay_by_chem[chem.name] = rows
            relay_rows.extend(rows)
        skipped = [d for d in cfg["distances"] if to_metres(d, cfg) < min_total]
        if skipped:
            print(f"  Not simulated with relays (hop shorter than {shortest_valid_distance(river):.3g} m, "
                  f"Pe < 1): {skipped} {cfg['distance_unit']}")
        save_csv(relay_rows, cfg, os.path.join(out_dir, "results_relay.csv"))
        save_relay_plot(results_by_chem, relay_by_chem, n_relays, cfg,
                        os.path.join(out_dir, "capacity_vs_distance_relay.png"))
        print(f"Saved: results/{config_name}/results_relay.csv and "
              f"results/{config_name}/capacity_vs_distance_relay.png")

    # --- Relay sweep: fixed Tx-Rx separation, more and more relays --------------------
    sweep_cfg = cfg.get("relay_sweep", {}) or {}
    if sweep_cfg.get("enabled", False):
        L = to_metres(sweep_cfg["tx_rx_separation"], cfg)
        sep_text = f"{sweep_cfg['tx_rx_separation']:g} {cfg['distance_unit']}"
        valid = [n for n in sweep_cfg["numbers_of_relays"]
                 if L / (n + 1) >= shortest_valid_distance(river)]
        print(f"\n=== Relay sweep: Tx-Rx separation {sep_text}, relays {valid} ===")
        sweep_by_chem, sweep_rows = {}, []
        for chem in chemicals:
            rows = [simulate_relay_link(chem, river, L, n, cfg["bit_interval_factor"],
                                        cfg["number_of_bits"], cfg["random_seed"])
                    for n in valid]
            print(f"\n{chem.name}")
            print(f"  {'relays':>6} {'hop (m)':>9} {'BER':>9} {'capacity (bit/' + cfg['capacity_per'] + ')':>26}")
            for r in rows:
                print(f"  {r.n_relays:6d} {r.hop_length_m:9.0f} {r.ber:9.2g} "
                      f"{capacity_in_chosen_unit(r, cfg):26.4g}")
            sweep_by_chem[chem.name] = rows
            sweep_rows.extend(rows)
        save_csv(sweep_rows, cfg, os.path.join(out_dir, "results_relay_sweep.csv"))
        save_relay_sweep_plot(sweep_by_chem, cfg, sep_text,
                              os.path.join(out_dir, "capacity_vs_relays.png"))
        print(f"Saved: results/{config_name}/results_relay_sweep.csv and "
              f"results/{config_name}/capacity_vs_relays.png")


if __name__ == "__main__":
    main()
