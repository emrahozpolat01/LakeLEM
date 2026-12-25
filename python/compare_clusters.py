"""LakeLEM: comparison of the two lake clusters
Emrah Özpolat and Eitan Shelef

Runs both clusters and compares K, C and D between discontinuous (Delta
Junction, DJC) and continuous (Toolik, TC) permafrost.
"""
import matplotlib.pyplot as plt

import delta_junction as djc
import toolik as tc
from lakelem.plots import plot_comparison

plot_comparison([djc.mdl, tc.mdl], [djc.mdl_D, tc.mdl_D], ["DJC", "TC"])

D1, D2 = djc.mdl.params[1], tc.mdl.params[1]
print(f"D, full model:     DJC {D1:.4f}, TC {D2:.4f} m2/yr, ratio {D1 / D2:.1f}")
D1, D2 = djc.mdl_D.params[0], tc.mdl_D.params[0]
print(f"D, diffusion only: DJC {D1:.4f}, TC {D2:.4f} m2/yr, ratio {D1 / D2:.1f}")

if __name__ == "__main__":
    plt.show()
