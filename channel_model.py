"""
channel_model.py
================

Physics and communication model of ONE river hop:

    transmitter (Tx)  --- river water, distance r --->  relay (Rx)

The transmitter sends bits with on-off keying (OOK):
    bit 1 -> release Q grams of a chemical into the river
    bit 0 -> release nothing
The relay measures the concentration with a sensor and decides 0 or 1.

Every function below implements one equation of the "Channel model" section
of the proposal. The equation number is written in each function.

Units used everywhere in this file:
    mass            g
    length          m
    time            s
    concentration   g/m^3   (1 g/m^3 = 1 mg/L)
    sensor output   V
"""

import math
from dataclasses import dataclass

import numpy as np


# =============================================================================
# Data containers
# =============================================================================
@dataclass
class River:
    """Properties of the river. They are the same for every chemical."""
    flow_speed: float      # u  [m/s]   mean speed of the water downstream
    dispersion: float      # D  [m^2/s] how fast a pulse spreads along the river
    cross_section: float   # A  [m^2]   width x mean depth


@dataclass
class Chemical:
    """A signalling chemical together with the sensor that measures it."""
    name: str
    release_mass: float       # Q        [g]  mass released for one bit 1
    loss_rate: float          # lambda   [1/s] loss by breakdown or adsorption
    sensor_gain: float        # g        [V per g/m^3] sensor output per concentration
    sensor_noise_std: float   # sigma_w  [V]  standard deviation of the sensor noise


@dataclass
class LinkResult:
    """Everything computed for one chemical at one distance."""
    chemical: str
    distance_m: float
    arrival_time_s: float         # Eq. (3)
    pulse_width_s: float          # FWHM, Eq. (3)
    peak_concentration: float     # c_peak [g/m^3], Eq. (3)
    peclet_number: float          # Pe = u r / D
    snr_peak: float               # g * c_peak / sigma_w (signal-to-noise ratio of one pulse)
    bit_interval_s: float         # Tb
    ber: float                    # bit error rate, averaged over the noise
    ber_counted: float            # bit error rate, counted errors / bits (Eq. 8)
    capacity_bit_per_use: float   # capacity per transmitted bit, 0 ... 1 (Eq. 8)
    capacity_bit_per_s: float     # capacity per use / Tb
    p_0_to_1: float = 0.0         # P(decide 1 | sent 0), averaged over the noise
    p_1_to_0: float = 0.0         # P(decide 0 | sent 1), averaged over the noise
    n_relays: int = 0             # relays between Tx and Rx (0 = direct link)
    hop_length_m: float = 0.0     # length of one hop (= distance_m when there is no relay)


# =============================================================================
# Step 1 - Transport in the river
# =============================================================================
def concentration_at_relay(t, chem: Chemical, river: River, distance: float):
    """Eq. (2): concentration at the relay at time t after ONE release.

        c1(t) = Q / (A * sqrt(4 pi D t)) * exp(-(r - u t)^2 / (4 D t)) * exp(-lambda t)

    t may be a number or a numpy array. For t <= 0 the result is 0
    (nothing has been released yet).
    """
    t = np.asarray(t, dtype=float)
    c = np.zeros_like(t)
    after_release = t > 0
    ts = t[after_release]

    Q, lam = chem.release_mass, chem.loss_rate
    u, D, A = river.flow_speed, river.dispersion, river.cross_section

    dilution = Q / (A * np.sqrt(4.0 * np.pi * D * ts))
    spreading = np.exp(-(distance - u * ts) ** 2 / (4.0 * D * ts))
    loss = np.exp(-lam * ts)
    c[after_release] = dilution * spreading * loss
    return c


def pulse_shape(chem: Chemical, river: River, distance: float):
    """Eq. (3): arrival time, pulse width (FWHM) and peak concentration.

    Valid when the flow dominates over diffusion (Peclet number >> 1).
    Returns a dictionary.
    """
    u, D, A = river.flow_speed, river.dispersion, river.cross_section
    travel_time = distance / u
    return {
        "arrival_time": travel_time,
        "pulse_width": 2.355 * math.sqrt(2.0 * D * distance / u ** 3),
        "peak_concentration": chem.release_mass * math.exp(-chem.loss_rate * travel_time)
                              / (A * math.sqrt(4.0 * math.pi * D * travel_time)),
        "peclet_number": u * distance / D,
    }


# =============================================================================
# Step 2 - Many bits: the pulses add up (inter-symbol interference)
# =============================================================================
def concentration_at_sampling_times(bits, bit_interval, chem, river, distance):
    """Eq. (6) evaluated at the sampling times of Eq. (7).

    The relay looks at the concentration only once per bit, at

        t_k = k * Tb + t_arrival.

    Eq. (6) says c_RX(t) = sum_j b_j * c1(t - j*Tb). At t = t_k this becomes

        c_RX(t_k) = sum_j b_j * c1((k - j)*Tb + t_arrival),

    which is a discrete convolution of the bit sequence with the numbers
    h[m] = c1(m*Tb + t_arrival). Bits sent BEFORE bit k (m > 0) and bits sent
    shortly AFTER it (m < 0, they can arrive early) both leak into the sample.
    """
    shape = pulse_shape(chem, river, distance)
    t_arr = shape["arrival_time"]
    sigma_t = shape["pulse_width"] / 2.355

    # Which neighbouring bits still matter? Keep m such that the time since
    # release, m*Tb + t_arr, lies between 0 and the end of the pulse tail.
    tail_end = max(3.0 * t_arr, t_arr + 12.0 * sigma_t)
    m_min = -int(math.floor(t_arr / bit_interval))           # earliest bit that can arrive
    m_max = int(math.ceil((tail_end - t_arr) / bit_interval))
    m = np.arange(m_min, m_max + 1)
    h = concentration_at_relay(m * bit_interval + t_arr, chem, river, distance)

    # samples[k] = sum_m bits[k - m] * h[m]
    full = np.convolve(bits, h)
    start = -m_min                                            # index of m = 0 in h
    return full[start:start + len(bits)]


# =============================================================================
# Step 3 - Sensor and detection
# =============================================================================
def sensor_output(concentration, chem: Chemical, rng):
    """Eq. (4) for an ideal, fast sensor (tau = 0) and constant background:

        y = g * c + w,   w ~ Normal(0, sigma_w^2)

    The constant background c_b is left out: with the threshold below it
    only shifts all values equally and does not change the BER.
    """
    noise = chem.sensor_noise_std * rng.standard_normal(len(concentration))
    return chem.sensor_gain * concentration + noise


def detection_threshold(chem: Chemical, river: River, distance: float):
    """Threshold gamma of Eq. (7): halfway up the output of ONE pulse,
    measured at the sampling time t_arrival."""
    t_arr = distance / river.flow_speed
    single_pulse = concentration_at_relay(t_arr, chem, river, distance)
    return 0.5 * chem.sensor_gain * float(single_pulse)


def detect_bits(y, threshold):
    """Eq. (7): decide 1 if y > gamma, otherwise 0."""
    return (y > threshold).astype(int)


# =============================================================================
# Step 4 - Performance: BER and capacity
# =============================================================================
def gaussian_tail(x):
    """Q-function: probability that a standard normal value is larger than x."""
    x = np.asarray(x, dtype=float)
    return 0.5 * np.array([math.erfc(v / math.sqrt(2.0)) for v in x.ravel()]).reshape(x.shape)


def error_probabilities(bits, clean_output, threshold, noise_std):
    """Probabilities of the two kinds of error, averaged over the noise.

    For every transmitted bit we know its noise-free sensor output (including
    the leakage from neighbouring bits). With Gaussian noise the chance that
    Eq. (7) decides wrongly is then known exactly:
        bit 0 decided as 1: Q((threshold - output) / sigma_w)
        bit 1 decided as 0: Q((output - threshold) / sigma_w)
    Averaging over all bits gives smooth results even when very few errors
    would be counted.

    Returns (p_0_to_1, p_1_to_0).
    """
    z = (threshold - clean_output) / noise_std
    p01 = float(np.mean(gaussian_tail(z[bits == 0])))
    p10 = float(np.mean(gaussian_tail(-z[bits == 1])))
    return p01, p10


def binary_channel_capacity(p01, p10, steps=2001):
    """Eq. (8): C = max over p(x) of I(X;Y) for a binary channel.

    p01 = P(decide 1 | sent 0), p10 = P(decide 0 | sent 1).
    The maximum is found by trying all input probabilities P(X=1) on a grid.
    Result in bit per channel use (0 = useless link, 1 = perfect link).
    """
    P = np.array([[1.0 - p01, p01],      # row: sent 0 -> decided 0 / 1
                  [p10, 1.0 - p10]])     # row: sent 1 -> decided 0 / 1
    best = 0.0
    for p1 in np.linspace(0.0, 1.0, steps):
        px = np.array([1.0 - p1, p1])
        py = px @ P
        info = 0.0
        for x in range(2):
            for y in range(2):
                joint = px[x] * P[x, y]
                if joint > 0 and py[y] > 0:
                    info += joint * math.log2(P[x, y] / py[y])
        best = max(best, info)
    return best


# =============================================================================
# Everything together
# =============================================================================
def simulate_link(chem: Chemical, river: River, distance: float,
                  bit_interval_factor: float, number_of_bits: int, seed: int) -> LinkResult:
    """Send random bits over one hop and measure BER and capacity."""
    rng = np.random.default_rng(seed)
    shape = pulse_shape(chem, river, distance)

    # Bit interval: a multiple of the pulse width (wider pulses need more time per bit)
    bit_interval = bit_interval_factor * shape["pulse_width"]

    # 1) random bits, 2) concentration at the relay, 3) sensor, 4) decision
    bits = rng.integers(0, 2, number_of_bits)
    conc = concentration_at_sampling_times(bits, bit_interval, chem, river, distance)
    y = sensor_output(conc, chem, rng)
    threshold = detection_threshold(chem, river, distance)
    decided = detect_bits(y, threshold)

    # Performance
    ber_counted = float(np.mean(decided != bits))
    p01, p10 = error_probabilities(bits, chem.sensor_gain * conc, threshold, chem.sensor_noise_std)
    ber = 0.5 * (p01 + p10)                       # equal numbers of 0s and 1s
    capacity = binary_channel_capacity(p01, p10)

    return LinkResult(
        chemical=chem.name,
        distance_m=distance,
        arrival_time_s=shape["arrival_time"],
        pulse_width_s=shape["pulse_width"],
        peak_concentration=shape["peak_concentration"],
        peclet_number=shape["peclet_number"],
        snr_peak=chem.sensor_gain * shape["peak_concentration"] / chem.sensor_noise_std,
        bit_interval_s=bit_interval,
        ber=ber,
        ber_counted=ber_counted,
        capacity_bit_per_use=capacity,
        capacity_bit_per_s=capacity / bit_interval,
        p_0_to_1=p01,
        p_1_to_0=p10,
        n_relays=0,
        hop_length_m=distance,
    )


# =============================================================================
# Relays: Tx -> relay -> ... -> relay -> Rx
# =============================================================================
def combine_hops(p01, p10, number_of_hops):
    """End-to-end error probabilities of identical hops in series.

    Each relay decides every bit (Eq. 7) and forwards its decision with the same
    chemical (decode-and-forward). A wrong decision at a relay is passed on.
    In matrix form: P_end_to_end = P_hop ^ number_of_hops, where
        P_hop = [[1 - p01, p01],
                 [p10,     1 - p10]].
    For small errors this gives BER_end_to_end ~ number_of_hops x BER_hop.
    Returns (p_0_to_1, p_1_to_0) of the whole link.
    """
    P_hop = np.array([[1.0 - p01, p01],
                      [p10, 1.0 - p10]])
    P = np.linalg.matrix_power(P_hop, number_of_hops)
    return float(P[0, 1]), float(P[1, 0])


def simulate_relay_link(chem: Chemical, river: River, total_distance: float, n_relays: int,
                        bit_interval_factor: float, number_of_bits: int, seed: int) -> LinkResult:
    """Tx -> relay(s) -> Rx over total_distance, with n_relays equally spaced relays.

    Assumptions:
      - every hop has the same length r = total_distance / (n_relays + 1);
      - every relay uses the same chemical and the same release mass as the Tx;
      - each hop is simulated with the single-hop model (simulate_link) at distance r;
      - the relays work as a pipeline, so the bit interval is that of ONE hop;
      - the pulse from the Tx that continues past a relay is NOT counted at the
        next receiver (optimistic; to be added later).
    """
    n_hops = n_relays + 1
    hop = simulate_link(chem, river, total_distance / n_hops,
                        bit_interval_factor, number_of_bits, seed)
    p01, p10 = combine_hops(hop.p_0_to_1, hop.p_1_to_0, n_hops)
    capacity = binary_channel_capacity(p01, p10)

    return LinkResult(
        chemical=chem.name,
        distance_m=total_distance,
        arrival_time_s=total_distance / river.flow_speed,   # water travel time Tx -> Rx
        pulse_width_s=hop.pulse_width_s,                     # of one hop
        peak_concentration=hop.peak_concentration,           # at each relay / Rx
        peclet_number=hop.peclet_number,                     # of one hop
        snr_peak=hop.snr_peak,                               # of one hop
        bit_interval_s=hop.bit_interval_s,                   # of one hop (pipeline)
        ber=0.5 * (p01 + p10),
        ber_counted=float("nan"),                            # not counted for relay links
        capacity_bit_per_use=capacity,
        capacity_bit_per_s=capacity / hop.bit_interval_s,
        p_0_to_1=p01,
        p_1_to_0=p10,
        n_relays=n_relays,
        hop_length_m=hop.distance_m,
    )
