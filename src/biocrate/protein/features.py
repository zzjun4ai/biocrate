from ..core.constants import AMINO_ACID_3_TO_1


def three_to_one(res_name):
    return AMINO_ACID_3_TO_1.get(res_name, "X")


def encode_angle_sincos(angle):
    import numpy as np

    if angle is None or np.isnan(angle):
        return [0.0, 0.0]

    rad = np.deg2rad(angle)
    return [float(np.sin(rad)), float(np.cos(rad))]


def normalize_hbond_energy(energy, min_energy=-10.0):
    import numpy as np

    if energy is None or np.isnan(energy):
        return 0.0

    energy = np.clip(energy, min_energy, 0.0)
    return float(-energy / abs(min_energy))
