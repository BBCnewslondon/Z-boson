import uproot
import numpy as np
import matplotlib.pyplot as plt
import vector
import awkward as ak
import os
from scipy.optimize import curve_fit

# --- 1. File and Tree Access ---
# Check if the file exists
if not os.path.exists("Run2012BC_DoubleMuParked_Muons.root"):
    print("Error: Data file not found!")
    print("Please download the file 'Run2012BC_DoubleMuParked_Muons.root'")
    print("from the CERN Open Data Portal and place it in the same directory as this script.")
    exit()

# Open the ROOT file and access the "Events" tree
try:
    file = uproot.open("Run2012BC_DoubleMuParked_Muons.root")
    events = file["Events"]
except Exception as e:
    print(f"Error opening or reading the ROOT file: {e}")
    exit()

# --- 2. Data Extraction ---
# Get the relevant data branches as Awkward Arrays
# We'll select events that have at least 2 muons to begin with
# This initial cut is done here to make processing faster
initial_cut = events["nMuon"].array() >= 2
branches = events.arrays(
    ["Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge"],
    cut=initial_cut,
    library="ak",
)

# --- 3. Vectorized Analysis ---
print("Starting vectorized analysis...")

# Create four-vectors for all muons in all events
muons = vector.zip({
    "pt": branches["Muon_pt"],
    "eta": branches["Muon_eta"],
    "phi": branches["Muon_phi"],
    "mass": branches["Muon_mass"],
    "charge": branches["Muon_charge"],
})

# 1. Apply Selection Cuts (the "detective" part)
# - Create all possible pairs of muons within each event
pairs = ak.combinations(muons, 2)
muon1, muon2 = ak.unzip(pairs)

# - Require opposite charges
opposite_charge_cut = muon1.charge * muon2.charge == -1

# - Require high transverse momentum
pt_cut = (muon1.pt > 25) & (muon2.pt > 25)

# - Combine the cuts
all_cuts = opposite_charge_cut & pt_cut

# - Apply the cuts to the pairs
good_pairs = pairs[all_cuts]
muon1_good, muon2_good = ak.unzip(good_pairs)

# 2. If a pair passes the cuts, calculate the invariant mass
# - Add the four-vectors to get the parent four-vector
p4_parent = muon1_good + muon2_good

# - Calculate and store the invariant mass
# Flatten the array and convert to NumPy for fitting and plotting
invariant_masses = ak.to_numpy(ak.flatten(p4_parent.mass))

print(f"Vectorized analysis finished. Found {len(invariant_masses)} candidate pairs.")

# --- 4. Plotting and Fitting ---
print("Plotting histogram and fitting...")

# Define the fit function: a Gaussian for the signal + a polynomial for the background
def fit_function(x, a, mean, sigma, c0, c1, c2):
    return (a * np.exp(- (x - mean)**2 / (2 * sigma**2)) +
            c0 + c1 * x + c2 * x**2)

# Create the histogram from the data
counts, bin_edges = np.histogram(invariant_masses, bins=100, range=(70, 110))
bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

# Provide initial guesses for the fit parameters
# These are crucial for a good fit
initial_params = [
    max(counts),  # a (amplitude)
    91,           # mean (peak position)
    2,            # sigma (width of the peak)
    0, 0, 0       # polynomial coefficients
]

try:
    # Perform the curve fit
    params, covariance = curve_fit(fit_function, bin_centers, counts, p0=initial_params)

    # Extract the fitted parameters
    a_fit, mean_fit, sigma_fit, c0_fit, c1_fit, c2_fit = params
    
    # Get the uncertainty on the mean (the mass)
    mass_error = np.sqrt(np.diag(covariance))[1]

    print(f"Fit successful! Measured Z Boson Mass: {mean_fit:.2f} ± {mass_error:.2f} GeV")

    # --- Plotting ---
    plt.figure(figsize=(12, 8))
    
    # Plot the histogram data
    plt.hist(invariant_masses, bins=100, range=(70, 110), label='Data', color='steelblue', alpha=0.8)
    
    # Plot the fit function
    x_fit = np.linspace(70, 110, 400)
    y_fit = fit_function(x_fit, *params)
    plt.plot(x_fit, y_fit, 'r-', label=f'Fit (Mass = {mean_fit:.2f} GeV)', linewidth=2)
    
    # Plot the vertical line at the peak
    plt.axvline(mean_fit, color='k', linestyle='--', label=f'Peak at {mean_fit:.2f} GeV')
    
    plt.title('Invariant Mass of Muon-Antimuon Pairs with Fit')
    plt.xlabel('Invariant Mass [GeV]')
    plt.ylabel('Number of Events')
    plt.legend()
    plt.grid(True)
    plt.savefig("Z_boson_mass_plot.png") # Save the plot to a file
    plt.show()

except RuntimeError:
    print("Fit did not converge. Plotting the histogram without a fit.")
    plt.figure(figsize=(10, 6))
    plt.hist(invariant_masses, bins=100, range=(70, 110))
    plt.title('Invariant Mass of Muon-Antimuon Pairs')
    plt.xlabel('Invariant Mass [GeV]')
    plt.ylabel('Number of Events')
    plt.grid(True)
    plt.show()

print("Analysis complete. The plot should be displayed.")
