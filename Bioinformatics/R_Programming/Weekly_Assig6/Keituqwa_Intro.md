This Shiny application facilitates the exploration and visualization of baseline data from the **Alzheimer’s Disease Neuroimaging Initiative (ADNI)**. Its purpose is to provide an interactive tool that allows researchers and students to inspect the dataset structure, explore qualitative and quantitative variables, and visualize relationships between selected features.

The app includes both **static and reactive tables and plots**, which enable interactive filtering of data, variable selection, and generation of corresponding visualizations. Using this application helps gain a better understanding of cohort characteristics, distributions, and associations in the baseline dataset.

**Instructions for using the app:**

**1. Introduction:** Provides an overview of the ADNI dataset and the app’s objectives.

**2. Static Table:** Displays general characteristics of the cohort. The Frequency Table presents qualitative variables, and the Statistical Summary presents quantitative data.

**3. Reactive Table**: Filters allow selection of a specific Gender and Diagnosis. The table updates automatically to show biomarker and cognitive score parameters for the selected subgroup.

**4. Static Plot:** Presents Age Distribution histograms, with a separate chart for each diagnosis.

**5. Reactive Plot:** Allows interaction with dynamic Boxplots. Users select a variable (ABETA.bl, PTAU.bl, or MMSE.bl) and filter by Gender to compare distributions and outliers across all diagnostic groups, including those not yet classified (NA).

![](Uvic_logo.png){width="576"}
