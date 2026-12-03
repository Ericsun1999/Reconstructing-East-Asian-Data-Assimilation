"""Recover the study's held-out site-years and predict their ordinal categories."""

from collections import defaultdict
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve
from scipy.special import ndtr


CATEGORIES = np.array([-2, -1, 0, 1])
CUTS = np.array([-1.5, -0.5, 0.5])
CUMULATIVE_OUTCOMES = CATEGORIES[:, None] <= CATEGORIES[:3]


def read_temperature_data(repo: Path):
    """Group individual reports by year and rounded station coordinates."""
    by_year = defaultdict(lambda: defaultdict(lambda: np.zeros(4, dtype=int)))
    workbook = load_workbook(
        repo / "Data/temperature index value.v1.xlsx", read_only=True, data_only=True
    )
    try:
        for row in workbook.worksheets[0].iter_rows(min_row=2, values_only=True):
            category, year, longitude, latitude = row[2], row[3], row[9], row[10]
            if category not in CATEGORIES or year not in range(1368, 1912):
                continue
            if longitude is None or latitude is None or not np.isfinite([longitude, latitude]).all():
                continue
            site = (round(longitude, 8), round(latitude, 8))
            by_year[int(year)][site][int(category) + 2] += 1
    finally:
        workbook.close()

    all_counts = np.zeros(4, dtype=int)
    validation_years = []
    for year, sites in sorted(by_year.items()):
        locations = sorted(sites)  # Numeric longitude, then numeric latitude, as in the R code.
        counts = np.array([sites[site] for site in locations])
        all_counts += counts.sum(axis=0)
        if len(locations) >= 5:
            validation_years.append((counts, distances_km(locations)))
    np.testing.assert_array_equal(all_counts, [6902, 3997, 114, 1792])
    if len(validation_years) != 452:
        raise ValueError("Expected 452 eligible years on the reference data.")
    return all_counts, validation_years


def r_random_state(seed):
    """Initialize the default R Mersenne-Twister state, including the state-index word."""
    for _ in range(50):
        seed = (69069 * seed + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        seed = (69069 * seed + 1) & 0xFFFFFFFF
        words.append(seed)
    generator = np.random.RandomState()
    generator.set_state(("MT19937", np.array(words[1:], dtype=np.uint32), 624, 0, 0.0))
    return generator


def sample_site(generator, number_of_sites):
    """One draw using the default R >= 3.6 sample.kind = 'Rejection'."""
    if not 1 < number_of_sites < 65536:
        raise ValueError("Expected a group of 2 to 65,535 sites.")
    mask = (1 << (number_of_sites - 1).bit_length()) - 1
    while True:
        uniform_word = int(generator.randint(0, 2**32, dtype=np.uint32))
        index = (uniform_word >> 16) & mask
        if index < number_of_sites:
            return index


def distances_km(sites):
    """Distances used by sp::spDists(longlat=TRUE), computed on WGS84."""
    longitude, latitude = np.radians(np.asarray(sites)).T
    mean_latitude = (latitude[:, None] + latitude) / 2
    half_latitude_difference = (latitude[:, None] - latitude) / 2
    half_longitude_difference = (longitude[:, None] - longitude) / 2
    sin_g_sq = np.sin(half_latitude_difference) ** 2
    sin_l_sq = np.sin(half_longitude_difference) ** 2
    cos_f_sq = np.cos(mean_latitude) ** 2
    s = sin_g_sq * (1 - sin_l_sq) + cos_f_sq * sin_l_sq
    c = (1 - sin_g_sq) * (1 - sin_l_sq) + (1 - cos_f_sq) * sin_l_sq
    s[s == 0] = 1e-30  # Protect the intermediate division on the diagonal.
    w = np.arctan(np.sqrt(s / c))
    r = np.sqrt(s * c) / w
    h1 = (3 * r - 1) / (2 * c)
    h2 = (3 * r + 1) / (2 * s)
    flattening = 1 / 298.257223563
    correction = h1 * (1 - cos_f_sq) * (1 - sin_g_sq) - h2 * cos_f_sq * sin_g_sq
    distances = 2 * 6378.137 * w * (1 + flattening * correction)
    np.fill_diagonal(distances, 0)
    return distances


def ordinal_covariance_lookup(standardized_cuts, max_correlation):
    """Integrate the derivative of the bivariate Gaussian probability over correlation."""
    rho = np.linspace(0, max_correlation, 1501)
    density_sum = np.zeros_like(rho)
    for left_cut in standardized_cuts:
        for right_cut in standardized_cuts:
            exponent = -(left_cut**2 - 2 * rho * left_cut * right_cut + right_cut**2)
            density_sum += np.exp(exponent / (2 * (1 - rho**2)))
    density_sum /= 2 * np.pi * np.sqrt(1 - rho**2)
    covariance = cumulative_simpson(density_sum, x=rho, initial=0)
    return PchipInterpolator(rho, covariance)


def predict_split(row, validation_years):
    """Apply the released split-specific covariance fit at every held-out site."""
    nugget = float(row["calibrated_sigma_epsilon2"])
    process_variance = float(row["calibrated_sigma_Y2"])
    total_variance = float(row["calibrated_total_variance"])
    spatial_range = float(row["calibrated_range_km"])
    standardized_cuts = CUTS / np.sqrt(total_variance)
    max_correlation = process_variance / total_variance
    covariance_at = ordinal_covariance_lookup(standardized_cuts, max_correlation)
    probabilities = np.diff(np.r_[0, ndtr(standardized_cuts), 1])
    mean_z = probabilities @ CATEGORIES
    variance_z = probabilities @ CATEGORIES**2 - mean_z**2
    first_moment = np.sqrt(total_variance) * np.exp(-standardized_cuts**2 / 2).sum()
    first_moment /= np.sqrt(2 * np.pi)

    generator = r_random_state(int(row["repetition_seed"]))
    forecasts = []
    outcomes = []
    for counts, distances in validation_years:
        withheld = sample_site(generator, len(counts))
        training_counts = counts.copy()
        training_counts[withheld] = 0
        locations, categories = np.nonzero(training_counts)
        multiplicities = training_counts[locations, categories]
        training_sites = np.repeat(locations, multiplicities)
        training_categories = np.repeat(CATEGORIES[categories], multiplicities)

        correlations = max_correlation * np.exp(-distances / spatial_range)
        covariance = covariance_at(correlations[training_sites[:, None], training_sites])
        np.fill_diagonal(covariance, variance_z)
        cross_covariance = first_moment * correlations[training_sites, withheld]
        weights = solve(covariance, cross_covariance, assume_a="pos", check_finite=False)
        predicted_mean = weights @ (training_categories - mean_z)
        mspe = process_variance - cross_covariance @ weights
        predicted_sd = np.sqrt(max(mspe, 0.0) + nugget)
        forecasts.append(ndtr((CUTS - predicted_mean) / predicted_sd))
        outcomes.append(counts[withheld])
    return np.array(forecasts), np.array(outcomes)
