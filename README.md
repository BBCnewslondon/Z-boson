# Z Boson Discovery Analysis

This project is a Python-based analysis to rediscover the Z boson by analyzing real particle collision data from the CERN Open Data Portal. The analysis identifies Z bosons by looking for their decay into a muon-antimuon pair (Z → μ⁺μ⁻).

## Dataset

The analysis uses the `Run2012BC_DoubleMuParked_Muons.root` dataset, which contains data from proton-proton collisions recorded by the CMS experiment at the LHC in 2012.

You can download the dataset from the CERN Open Data Portal:
[http://opendata.cern.ch/record/15032](http://opendata.cern.ch/record/15032)

**Please place the downloaded `.root` file in the same directory as the analysis script.**

## Setup

### 1. Python Environment
It is recommended to use a virtual environment to manage the project's dependencies.

### 2. Install Dependencies
The required Python libraries are listed in the `requirements.txt` file. You can install them using pip:
```bash
pip install -r requirements.txt
```
The key libraries used are:
- `uproot`: To read the CERN `.root` data files.
- `numpy`: For numerical operations.
- `awkward`: For handling jagged data structures from the collision events.
- `vector`: For four-vector calculations.
- `matplotlib`: For plotting the final histogram.
- `scipy`: For fitting the data to find the Z boson mass.

## Running the Analysis

To run the analysis, simply execute the `analysis.py` script:
```bash
python analysis.py
```
The script will:
1.  Open and read the data file.
2.  Perform a vectorized analysis to select candidate muon pairs.
3.  Calculate the invariant mass for each pair.
4.  Fit the resulting mass distribution to a function to precisely measure the Z boson's mass.
5.  Generate a plot showing the invariant mass distribution, the fitted curve, and the measured mass of the Z boson.

## Methodology

The analysis is based on the principle of **invariant mass**.

1.  **Event Selection:** The script filters collision events to find those that are consistent with a Z boson decay:
    - It looks for events with at least two muons.
    - It requires these two muons to have opposite electric charges.
    - It applies a momentum cut, requiring each muon to have a transverse momentum (`pt`) greater than 25 GeV to reduce background noise.

2.  **Invariant Mass Calculation:** For each pair of muons that passes the selection, their four-vectors are added together to reconstruct the properties of the parent particle. The invariant mass of this parent particle is then calculated.

3.  **Histogramming and Fitting:** The invariant masses of all candidate pairs are plotted in a histogram. If the Z boson exists and decays into muons, there will be a statistically significant excess of events (a "peak" or "bump") in the histogram at the mass of the Z boson. A Gaussian function is fitted to this peak to determine its center, which corresponds to the measured mass.

## Expected Results

The script will produce a plot displaying a histogram of the invariant mass of the selected muon pairs. You should see a distinct peak centered at approximately **91 GeV**, which is the mass of the Z boson. This peak represents the successful rediscovery of the Z boson from the data.

![Z Boson Mass Plot](Figure_1.png)
