Plateau potentials underlie calcium indicator signals in vivo

Alejandre-García T, Yuste R

Neurotechnology Center, Dept. Biological Sciences, Columbia University; New York, 10027, USA.

Motion correction of image series was performed using a custom MATLAB script (https://github.com/shymkivy/motion_corr_YS), based on Suite2P algorithm, followed by Kalman stack filtering. Region of interest (ROI) were drawn manually in ImageJ to select the patched neurons. Fluorescence across frames was quantified as the mean gray value within each ROI, that correspond to Result file for a representative neuron located in the data_pyr folder. 
Read parameters per neuron:

All voltage and image parameters and results were read using A_Read_Voltage_and_Imagen.m. For the representative neuron, the data can be loaded from the data_pry folder (the same dataset used in GCamp8mLinearR_4.m). This script performs baseline estimation and normalization of the calcium signal, as well as detection of action potentials and plateau thresholds for spike estimation based on membrane-voltage parameters, which were manually adjusted when necessary.

Figure 1. Neuronal membrane-voltage distribution.
Voltage data from the selected neurons were analyzed (located in Data folder) using Hist_analysis.m and evaluated using the Bayesian Information Criterion (BIC). Gaussian mixture models with K = 1–6 components were fitted using fitgmdist (full covariance, 10 random initializations, regularization value = 1e−6). A model with K = 3 components provided a statistically indistinguishable fit (ΔBIC < 1%).

Figure 2. Linear regressions of a representative pyramidal neuron
Discrete bursts associated with calcium transients were isolated using burst_detection_in_calcium.m. Events were required to have an instantaneous firing rate < 2 Hz (i.e., ISI ≥ 500 ms) around the event. Under this criterion, electrical patterns were classified as: isolated action potentials (single AP; half-width < 2 ms), isolated plateaus (single plateau), AP bursts, or plateau bursts.

Figure 2. Comparison of R square values across neurons. 
BoxPlots_FITs.m was used to compare linear regression models relating peak ΔF/F to (1) event half-width, (2) AP count per event, and (3) mean AP frequency across neurons.
Figure 2. Correlation analysis between calcium and electrophysiology
Corr_Calcium_Ephys.m was used to relate ΔF/F to two predictors derived from simultaneously recorded membrane potential: (1) the half-width of suprathreshold depolarizations (as a measure of plateau potentials), and (2) AP count per time bin.

Each predictor was binarized (1 = event present, 0 = absent) using the half-width criterion and an AP-count threshold, respectively. The resulting binary time series were low-pass filtered using a second-order Butterworth filter (cutoff frequency: 0.1–1 Hz) implemented with MATLAB’s butter and filtfilt functions to achieve zero-phase filtering. The smoothed predictors were then resampled to the imaging frame rate and compared with the corresponding ΔF/F calcium traces using Pearson correlation.

