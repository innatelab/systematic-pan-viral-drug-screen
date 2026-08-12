"""
Dose-Response Curve Fitting using 4-Parameter Logistic (4PL) Model

Fits dose-response data to the Hill equation and generates publication-ready figures.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# ============================================================================
# Configuration
# ============================================================================
INPUT_FILE = "DRC_forPlotting.csv"
OUTPUT_DIR = "figures"
RESULTS_FILE = "dose_response_results.csv"

# Plot settings (publication-ready)
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 12,
        "axes.linewidth": 1.2,
        "xtick.major.width": 1.2,
        "ytick.major.width": 1.2,
        "pdf.fonttype": 42,  # Embed fonts as TrueType (editable in Illustrator)
        "ps.fonttype": 42,
    }
)


# ============================================================================
# Model Definition
# ============================================================================
def logistic_4pl(x, bottom, top, ic50, hill_slope):
    """
    4-Parameter Logistic (4PL) / Hill equation for dose-response curves.

    Parameters:
        x: concentration
        bottom: minimum response (at high concentration)
        top: maximum response (at low concentration)
        ic50: concentration at 50% response
        hill_slope: steepness of the curve
    """
    return bottom + (top - bottom) / (1 + (x / ic50) ** hill_slope)


# ============================================================================
# Main Analysis
# ============================================================================
# Create output directory
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Load data
df = pd.read_csv(INPUT_FILE)
drugs = df["drug_names"].unique()

# Store results for all drugs
results = []

for drug in drugs:
    drug_data = df[df["drug_names"] == drug]
    concentration = drug_data["concentration"].values
    mean_response = drug_data["Mean"].values

    # Fit 4PL model
    p0 = [min(mean_response), max(mean_response), 1.0, 1.0]
    popt, pcov = curve_fit(
        logistic_4pl, concentration, mean_response, p0=p0, maxfev=10000
    )
    bottom, top, ic50, hill_slope = popt

    # Calculate standard errors from covariance matrix
    perr = np.sqrt(np.diag(pcov))

    # Store results
    results.append(
        {
            "drug": drug,
            "bottom": bottom,
            "top": top,
            "IC50": ic50,
            "hill_slope": hill_slope,
            "IC50_SE": perr[2],
        }
    )

    print(f"\n{drug}:")
    print(f"  IC50: {ic50:.4f} ± {perr[2]:.4f}")
    print(f"  Hill slope: {hill_slope:.2f}")

    # Generate fitted curve
    x_fit = np.logspace(
        np.log10(concentration.min()), np.log10(concentration.max()), 100
    )
    y_fit = logistic_4pl(x_fit, *popt)

    # Create figure
    fig, ax = plt.subplots(figsize=(4, 3))

    ax.scatter(concentration, mean_response, color="black", s=50, zorder=5)
    ax.plot(x_fit, y_fit, "-", color="black", linewidth=1.5)

    ax.set_xscale("log")
    ax.set_xlabel("Concentration (µM)")
    ax.set_ylabel("GFP / RFP Intensity Ratio")
    ax.set_title(drug)

    # plt.tight_layout()

    # Save BEFORE show (show() clears the figure)
    output_path = os.path.join(OUTPUT_DIR, f"{drug}_dose_response.png")
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.savefig(
        output_path.replace(".png", ".svg"), format="svg"
    )  # Vector format for publication
    plt.show()
    plt.close()

# Save all results to CSV
results_df = pd.DataFrame(results)
results_df.to_csv(os.path.join(OUTPUT_DIR, RESULTS_FILE), index=False)
print(f"\nResults saved to {OUTPUT_DIR}/")
