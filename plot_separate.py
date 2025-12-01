import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Distance midpoints (km)
distances = [0.05, 0.16, 0.285, 0.43, 0.605, 0.825, 1.1, 1.5, 2.0, 2.65, 3.45, 4.45, 5.7, 7.25, 9.0, 11.4, 14.45, 18.0, 22.3, 27.5]

# GPUFF data (A, B, C, D)
gpuff_A = [1.36792e-03, 2.52492e-04, 9.33515e-05, 4.16616e-05, 2.11356e-05, 1.09849e-05, 5.79840e-06, 3.07838e-06, 1.63621e-06, 9.14803e-07, 5.26802e-07, 3.12728e-07, 1.86746e-07, 1.12404e-07, 7.08042e-08, 4.16468e-08, 2.55511e-08, 1.60651e-08, 1.03139e-08]
gpuff_B = [3.08609e-03, 7.92631e-04, 3.55987e-04, 1.86019e-04, 1.07760e-04, 6.36521e-05, 3.80696e-05, 2.28748e-05, 1.37575e-05, 8.61789e-06, 5.52819e-06, 3.63399e-06, 2.40020e-06, 1.59546e-06, 1.10004e-06, 7.17783e-07, 4.84513e-07, 3.33566e-07, 2.33534e-07]
gpuff_C = [5.32352e-03, 1.47016e-03, 6.89096e-04, 3.72773e-04, 2.22330e-04, 1.35068e-04, 8.30295e-05, 5.12645e-05, 3.16799e-05, 2.03463e-05, 1.33646e-05, 8.98421e-06, 6.06676e-06, 4.12155e-06, 2.89867e-06, 1.93499e-06, 1.33383e-06, 9.36757e-07, 6.68433e-07]
gpuff_D = [1.44383e-02, 4.47733e-03, 2.24686e-03, 1.28462e-03, 8.02687e-04, 5.10032e-04, 3.27574e-04, 2.11231e-04, 1.36318e-04, 9.11118e-05, 6.21566e-05, 4.33058e-05, 3.02958e-05, 2.13113e-05, 1.54709e-05, 1.07104e-05, 7.63451e-06, 5.53519e-06, 4.07160e-06]

# RCAP data (A, B, C, D)
rcap_A = [1.07726e-02, 5.59357e-04, 1.53524e-04, 5.82193e-05, 2.20926e-05, 9.16035e-06, 6.07791e-06, 4.64870e-06, 3.56096e-06, 2.76129e-06, 2.17633e-06, 1.73705e-06, 1.39627e-06, 1.12567e-06, 9.18513e-07, 7.44001e-07, 6.00780e-07, 4.91778e-07, 4.06381e-07, 3.38338e-07]
rcap_B = [2.09440e-02, 1.51953e-03, 3.72639e-04, 1.62342e-04, 9.09544e-05, 4.78708e-05, 2.38031e-05, 1.15749e-05, 5.71680e-06, 3.70069e-06, 2.89386e-06, 2.30976e-06, 1.85662e-06, 1.49680e-06, 1.22135e-06, 9.89297e-07, 7.98856e-07, 6.53916e-07, 5.40364e-07, 4.49887e-07]
rcap_C = [8.20228e-03, 9.12662e-04, 3.53566e-04, 2.04156e-04, 1.30322e-04, 8.38723e-05, 5.29189e-05, 3.28283e-05, 2.00858e-05, 1.24460e-05, 7.90775e-06, 5.13121e-06, 3.38410e-06, 2.30208e-06, 1.69370e-06, 1.31463e-06, 1.05267e-06, 8.61154e-07, 7.11604e-07, 5.92455e-07]
rcap_D = [1.95652e-02, 2.40859e-03, 9.66404e-04, 5.08959e-04, 3.03269e-04, 1.96165e-04, 1.33559e-04, 9.34856e-05, 6.55106e-05, 4.60280e-05, 3.25643e-05, 2.31510e-05, 1.64600e-05, 1.16589e-05, 8.36728e-06, 5.90784e-06, 4.13237e-06, 2.94940e-06, 2.13509e-06, 1.56343e-06]

distances_gpuff = distances[:-1]

# ============================================
# Figure 1: GPUFF only
# ============================================
fig1, ax1 = plt.subplots(figsize=(10, 7))

ax1.loglog(distances_gpuff, gpuff_A, 'r-', linewidth=2.5, label='Stability A', marker='o', markersize=5)
ax1.loglog(distances_gpuff, gpuff_B, color='orange', linestyle='-', linewidth=2.5, label='Stability B', marker='s', markersize=5)
ax1.loglog(distances_gpuff, gpuff_C, 'g-', linewidth=2.5, label='Stability C', marker='^', markersize=5)
ax1.loglog(distances_gpuff, gpuff_D, 'b-', linewidth=2.5, label='Stability D', marker='d', markersize=5)

ax1.set_xlabel('Distance (km)', fontsize=14)
ax1.set_ylabel('Center Air Concentration (Bq-s/m³)', fontsize=14)
ax1.set_title('GPUFF: Center Air Concentration by Stability Class', fontsize=16, fontweight='bold')
ax1.grid(True, which='both', linestyle='-', alpha=0.3)
ax1.grid(True, which='minor', linestyle=':', alpha=0.2)
ax1.legend(loc='upper right', fontsize=12)
ax1.set_xlim([0.03, 35])
ax1.set_ylim([1e-8, 1e-1])

plt.tight_layout()
plt.savefig('c:/code/RCAP_DoseProejction (3)/RCAP_DoseProejction/gpuff_only.png', dpi=150, bbox_inches='tight')
print("Saved: gpuff_only.png")
plt.close()

# ============================================
# Figure 2: RCAP only
# ============================================
fig2, ax2 = plt.subplots(figsize=(10, 7))

ax2.loglog(distances, rcap_A, 'r-', linewidth=2.5, label='Stability A', marker='o', markersize=5)
ax2.loglog(distances, rcap_B, color='orange', linestyle='-', linewidth=2.5, label='Stability B', marker='s', markersize=5)
ax2.loglog(distances, rcap_C, 'g-', linewidth=2.5, label='Stability C', marker='^', markersize=5)
ax2.loglog(distances, rcap_D, 'b-', linewidth=2.5, label='Stability D', marker='d', markersize=5)

ax2.set_xlabel('Distance (km)', fontsize=14)
ax2.set_ylabel('Center Air Concentration (Bq-s/m³)', fontsize=14)
ax2.set_title('RCAP: Center Air Concentration by Stability Class', fontsize=16, fontweight='bold')
ax2.grid(True, which='both', linestyle='-', alpha=0.3)
ax2.grid(True, which='minor', linestyle=':', alpha=0.2)
ax2.legend(loc='upper right', fontsize=12)
ax2.set_xlim([0.03, 35])
ax2.set_ylim([1e-8, 1e-1])

plt.tight_layout()
plt.savefig('c:/code/RCAP_DoseProejction (3)/RCAP_DoseProejction/rcap_only.png', dpi=150, bbox_inches='tight')
print("Saved: rcap_only.png")
plt.close()

print("Done!")
