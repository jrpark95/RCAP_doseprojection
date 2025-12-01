import math

# Ring boundaries (km)
ring_boundaries = [0, 0.10, 0.22, 0.35, 0.51, 0.70, 0.95, 1.28, 1.72, 2.31,
                   3.03, 3.92, 5.00, 6.36, 8.06, 10.00, 12.81, 16.09, 19.98, 24.57, 30.00]
midpoints_km = [(ring_boundaries[i] + ring_boundaries[i+1]) / 2 for i in range(len(ring_boundaries)-1)]
midpoints_m = [x * 1000 for x in midpoints_km]

# NEW DATA: rel_heat = 0, deposition = off (all n)
data = {
    'A': [1.07726e-02, 5.59357e-04, 1.53524e-04, 5.82193e-05, 2.20926e-05, 9.16035e-06,
          6.07791e-06, 4.64870e-06, 3.56096e-06, 2.76129e-06, 2.17633e-06, 1.73705e-06,
          1.39627e-06, 1.12567e-06, 9.18513e-07, 7.44001e-07, 6.00780e-07, 4.91778e-07,
          4.06381e-07, 3.38338e-07],
    'B': [2.09440e-02, 1.51953e-03, 3.72639e-04, 1.62342e-04, 9.09544e-05, 4.78708e-05,
          2.38031e-05, 1.15749e-05, 5.71680e-06, 3.70069e-06, 2.89386e-06, 2.30976e-06,
          1.85662e-06, 1.49680e-06, 1.22135e-06, 9.89297e-07, 7.98856e-07, 6.53916e-07,
          5.40364e-07, 4.49887e-07],
    'C': [8.20228e-03, 9.12662e-04, 3.53566e-04, 2.04156e-04, 1.30322e-04, 8.38723e-05,
          5.29189e-05, 3.28283e-05, 2.00858e-05, 1.24460e-05, 7.90775e-06, 5.13121e-06,
          3.38410e-06, 2.30208e-06, 1.69370e-06, 1.31463e-06, 1.05267e-06, 8.61154e-07,
          7.11604e-07, 5.92455e-07],
    'D': [1.95652e-02, 2.40859e-03, 9.66404e-04, 5.08959e-04, 3.03269e-04, 1.96165e-04,
          1.33559e-04, 9.34856e-05, 6.55106e-05, 4.60280e-05, 3.25643e-05, 2.31510e-05,
          1.64600e-05, 1.16589e-05, 8.36728e-06, 5.90784e-06, 4.13237e-06, 2.94940e-06,
          2.13509e-06, 1.56343e-06],
    'E': [2.61644e-02, 3.30263e-03, 1.36390e-03, 7.33151e-04, 4.42569e-04, 2.87274e-04,
          1.95253e-04, 1.36890e-04, 9.68503e-05, 6.91360e-05, 4.98259e-05, 3.61005e-05,
          2.61488e-05, 1.88582e-05, 1.37581e-05, 9.87433e-06, 7.01728e-06, 5.08040e-06,
          3.72626e-06, 2.76201e-06],
    'F': [7.58465e-02, 9.57428e-03, 3.95407e-03, 2.12289e-03, 1.26771e-03, 7.94631e-04,
          5.04988e-04, 3.23932e-04, 2.10468e-04, 1.42658e-04, 1.01801e-04, 7.53668e-05,
          5.67580e-05, 4.28331e-05, 3.26079e-05, 2.43538e-05, 1.79175e-05, 1.33244e-05,
          9.97892e-06, 7.51808e-06]
}

# Tadmor & Gur coefficients (Table 2-4)
tadmor_gur = {
    'A': {'ay': 0.3658, 'by': 0.9031, 'az': 0.00025, 'bz': 2.125},
    'B': {'ay': 0.2751, 'by': 0.9031, 'az': 0.0019, 'bz': 1.6021},
    'C': {'ay': 0.2089, 'by': 0.9031, 'az': 0.2, 'bz': 0.8543},
    'D': {'ay': 0.1474, 'by': 0.9031, 'az': 0.3, 'bz': 0.6532},
    'E': {'ay': 0.1046, 'by': 0.9031, 'az': 0.4, 'bz': 0.6021},
    'F': {'ay': 0.0722, 'by': 0.9031, 'az': 0.2, 'bz': 0.6020}
}

# NUREG/CR-7161 coefficients (Table 2-5)
nureg7161 = {
    'A': {'ay': 0.7507, 'by': 0.866, 'az': 0.0361, 'bz': 1.277},
    'B': {'ay': 0.7507, 'by': 0.866, 'az': 0.0361, 'bz': 1.277},
    'C': {'ay': 0.4063, 'by': 0.865, 'az': 0.2036, 'bz': 0.859},
    'D': {'ay': 0.2779, 'by': 0.881, 'az': 0.2636, 'bz': 0.751},
    'E': {'ay': 0.2158, 'by': 0.866, 'az': 0.2463, 'bz': 0.619},
    'F': {'ay': 0.2158, 'by': 0.866, 'az': 0.2463, 'bz': 0.619}
}

def calc_sigma(x, a, b):
    return a * (x ** b)

def calc_sigma_product_from_chi(chi, Q, u):
    return Q / (2 * math.pi * u * chi)

Q = 10.0 * 0.99  # Cs-137: 10 Bq * 0.99 release fraction
u = 2.2  # wind speed m/s

print("=" * 80)
print("RCAP Sigma Model Analysis")
print("Conditions: rel_heat=0, deposition=off")
print("=" * 80)

print("\n" + "=" * 80)
print("1. Exponent Analysis (by + bz) from concentration ratios")
print("=" * 80)

results = {}
for stab in ['A', 'B', 'C', 'D', 'E', 'F']:
    chi_data = data[stab]

    exponents = []
    for i1, i2 in [(5, 10), (6, 11), (7, 12), (8, 13), (9, 14)]:
        x1, x2 = midpoints_m[i1], midpoints_m[i2]
        chi1, chi2 = chi_data[i1], chi_data[i2]
        b_sum = math.log(chi1/chi2) / math.log(x2/x1)
        exponents.append(b_sum)

    avg_exp = sum(exponents) / len(exponents)
    results[stab] = avg_exp

    tg = tadmor_gur[stab]
    nr = nureg7161[stab]
    b_tg = tg['by'] + tg['bz']
    b_nr = nr['by'] + nr['bz']

    diff_tg = abs(avg_exp - b_tg)
    diff_nr = abs(avg_exp - b_nr)

    better = "T-G" if diff_tg < diff_nr else "NR7161"

    print(f"\nStability {stab}:")
    print(f"  RCAP (by+bz) = {avg_exp:.4f}")
    print(f"  T-G  (by+bz) = {b_tg:.4f}  (diff = {diff_tg:.4f})")
    print(f"  NR   (by+bz) = {b_nr:.4f}  (diff = {diff_nr:.4f})")
    print(f"  >>> Better match: {better}")

print("\n" + "=" * 80)
print("2. Summary Table")
print("=" * 80)
print(f"\n{'Stab':>6} | {'RCAP':>8} | {'T-G':>8} | {'NR7161':>8} | {'T-G diff':>10} | {'NR diff':>10} | Better")
print("-" * 75)

tg_wins = 0
nr_wins = 0
for stab in ['A', 'B', 'C', 'D', 'E', 'F']:
    tg = tadmor_gur[stab]
    nr = nureg7161[stab]
    b_tg = tg['by'] + tg['bz']
    b_nr = nr['by'] + nr['bz']
    rcap = results[stab]
    diff_tg = abs(rcap - b_tg)
    diff_nr = abs(rcap - b_nr)
    better = "T-G" if diff_tg < diff_nr else "NR7161"
    if diff_tg < diff_nr:
        tg_wins += 1
    else:
        nr_wins += 1
    print(f"{stab:>6} | {rcap:>8.4f} | {b_tg:>8.4f} | {b_nr:>8.4f} | {diff_tg:>10.4f} | {diff_nr:>10.4f} | {better}")

print("\n" + "=" * 80)
print("CONCLUSION")
print("=" * 80)
print(f"\nTadmor-Gur wins: {tg_wins}/6")
print(f"NUREG/CR-7161 wins: {nr_wins}/6")

if tg_wins > nr_wins:
    print("\n>>> RCAP 'T-G_Modi' uses Tadmor-Gur based dispersion coefficients")
else:
    print("\n>>> RCAP 'T-G_Modi' uses NUREG/CR-7161 based dispersion coefficients")
