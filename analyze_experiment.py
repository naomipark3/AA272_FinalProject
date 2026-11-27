import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

#folder containing processed CORS data
data_dir = Path("cors_algorithm_data/p222_2026_310")

def main():
    #load OLS and WLS position estimates
    ols = pd.read_csv(data_dir / "p2223100_ols.csv")
    wls = pd.read_csv(data_dir / "p2223100_wls.csv")

    #match observations by gps timestamp
    results = pd.merge(ols, wls, on="t_gps", suffixes=("_ols", "_wls"), validate="one_to_one")

    print("OLS epochs:", len(ols))
    print("WLS epochs:", len(wls))
    print("Matched epochs:", len(results))

    print("\nFirst five matched epochs:")
    print(results[["t_gps", "n_sats_ols", "n_sats_wls", "pdop_ols", "pdop_wls"]].head())


    # Convert timestamps to elapsed time in hours
    time_hours = (
        results["t_gps"] - results["t_gps"].iloc[0]
    ) / 3600

    # Plot satellite availability
    plt.figure(figsize=(10, 5))

    plt.plot(
        time_hours,
        results["n_sats_ols"],
        label="OLS",
        linewidth=1.5
    )

    plt.plot(
        time_hours,
        results["n_sats_wls"],
        label="WLS",
        linestyle="--",
        linewidth=1.5
    )

    plt.xlabel("Elapsed Time (hours)")
    plt.ylabel("Number of Satellites")
    plt.title("Satellite Availability During CORS Recording")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()

    # Temporary reference: mean OLS position
    reference = ols[["x", "y", "z"]].mean().to_numpy()

    # Calculate 3D deviations from the reference
    ols_positions = ols[["x", "y", "z"]].to_numpy()
    wls_positions = wls[["x", "y", "z"]].to_numpy()

    ols_deviation = np.linalg.norm(
        ols_positions - reference, axis=1
    )

    wls_deviation = np.linalg.norm(
        wls_positions - reference, axis=1
    )

    print("\nMean 3D positioning deviation:")
    print(f"OLS: {np.mean(ols_deviation):.3f} m")
    print(f"WLS: {np.mean(wls_deviation):.3f} m")


if __name__ == "__main__":
    main()