# Data and code for: Behavioral divergence during rapid range expansion of a native amphibian

Authors and contact information withheld for double-anonymous review.
They will be added when the data are archived on acceptance.

## Study description

This repository contains the data and R code used to compare behavior between historical and recently expanded populations of the green treefrog (_Hyla cinerea_),
which has rapidly expanded its range in Illinois, Indiana and Kentucky (USA). In 2024, we collected 83 adult males from four expanded and four historical populations,
recorded their aggressive calling in response to field playbacks, and measured their latency to exit a shelter and their movement in a novel arena in the laboratory.
We estimated the repeatability of each behavior, compared behaviors between expanded and historical populations, and tested for correlations among behaviors.
The code reproduces all statistical results (Tables 1–4, S2–S3) and Figures 2, 4, 5 and S1.

### Associated study

Paper currently in review, will be updated later

---

## Repository structure

```
├── data/
│   ├── emergence_long.csv
│   ├── movement_long.csv
│   ├── acoustic_results.csv
│   ├── all_traits.csv
│   ├── gtf_behavior_master_sheet.csv
│   ├── agg.wav
│   ├── adv.wav
│   └── playback.wav
├── scripts/
│   ├── 01_behavior_analysis.R
│   ├── 02_trait_correlations.R
│   └── 03_figures.R
├── outputs/
│   └── figures/        (not included; created automatically by 03_figures.R)
├── greentreefrog_expansion_behavior.Rproj
└── README.md
```

---

## Data files

### acoustic_results.csv

Contains the results of the acoustic playback experiment. Each row represents an individual frog (n = 83)
and includes the number of aggressive and total calls produced during a 3-min playback trial.

- `id`: individual frog identification
- `total_calls`: total number of calls (aggressive + advertisement) during the 3-min playback (count)
- `call_rate`: calls per minute (total_calls / 3)
- `aggressive`: number of aggressive calls during the 3-min playback (count)
- `proportion_aggressive`: proportion of aggressive calls (aggressive / total_calls)
- `mass`: body mass (g)
- `svl`: snout–vent length (mm)
- `date`: date of playback trial (M/D/YY)
- `time`: time of playback trial (HHMM, 24-h clock)
- `collector`: person who recorded the trial
- `county`: collection population (county)
- `population`: Expanded or Historical range
- `body_temp`: skin-surface temperature after recording (°C)
- `chorus_spl`: root-mean-square sound pressure level of the chorus at the male's calling site (dB)

### all_traits.csv

Contains behavioral and morphological data for each individual that completed the laboratory tests (n = 81), with one row per frog.
Used for the correlation between body mass and SVL (Methods) and the correlations among behavioral traits (Table 4).

- `id`: individual frog ID
- `population`: collection population (county)
- `range`: Expanded or Historical range
- `year`: year of the earliest published or agency record of _H. cinerea_ in the county
- `mass`: body mass (g)
- `svl`: snout–vent length (mm)
- `latency_exit1`, `latency_exit2`: latency to exit the shelter in tests 1 and 2 (s; 1200 = did not exit)
- `latency_movement1`, `latency_movement2`: latency to first movement in tests 1 and 2 (s; 1800 = did not move)
- `jump1`, `jump2`: number of jumping events in tests 1 and 2 (count)
- `aggressive`: proportion of aggressive calls (aggressive / total calls)

### emergence_long.csv

Contains latency-to-exit measurements from the emergence tests, with one row per frog per test (two tests per frog; n = 81 frogs).

- `id`: individual frog ID
- `population`: collection population (county)
- `range`: Expanded or Historical range
- `mass`: body mass (g)
- `svl` : snout–vent length (mm)
- `trial`: test number (`boldness1` = first test, `boldness2` = second test)
- `latency`: latency to fully exit the shelter (s; tests ended at 1200 s)
- `event`: 1 = frog exited the shelter; 0 = did not exit within 1200 s (right-censored)

### movement_long.csv

Contains movement measurements from the arena tests, with one row per frog per test per measure (two tests per frog; n = 81 frogs).

- `id`: individual frog ID
- `population`: collection population (county)
- `range`: Expanded or Historical range
- `mass`: body mass (g)
- `svl` : snout–vent length (mm)
- `measure`: behavior measured (see below)
- `trial`: test number (1 or 2)
- `value`: value of that behavior (units below)

Values of `measure`:

- `latency`: latency to first movement (s; tests ended at 1800 s, 1800 = did not move)
- `numb_exploration_occurrences`: number of movement events (count)
- `exploration`: time spent moving (s)
- `floor`: time spent on the arena floor (s)
- `jumps`: number of jumping events (count)
- `percent_total_explore`, `percent_total_floor`: percentage of the test spent moving or on the floor

The measure names `exploration` and `numb_exploration_occurrences` are the original column names; the manuscript calls these time spent moving and number of movement events.

### gtf_behavior_master_sheet.csv

Contains collection and testing records for each frog, with one row per frog (n = 83). Used for Table S2 (collection dates and test start times).

- `id`: individual frog ID
- `acoustic_file`: name of the playback-response recording
- `box_id`: housing container number
- `sex`: sex (all male)
- `mass`: body mass (g)
- `svl`: snout–vent length (mm)
- `date_collected`: collection date (M/D/YY)
- `time_collected`: collection time (HHMM, 24-h clock)
- `county`: collection county
- `personal_tag`: field tag number
- `museum_number`: voucher specimen catalogue number
- `body_temp`: skin-surface temperature after the playback recording (°C)
- `chorus_spl`: chorus sound pressure level at the male's calling site (dB)
- `temp_of_arena_before_exploratory1`, `temp_of_arena_before_boldness1`, `temp_of_arena_before_exploratory2`, `temp_of_arena_before_boldness2`: arena temperature before each test (°C)
- `exploration_trial_1_date`, `exploration_trial_2_date`, `boldness_trial_1_date`, `boldness_trial_2_date`: date of each arena ("exploration") and emergence ("boldness") test (M/D/YY)
- `exploration_trial_1_start`, `exploration_trial_2_start`, `boldness_trial_1_start`, `boldness_trial_2_start`: start time of each test (HHMM, 24-h clock)
- `comments`: notes (e.g., noting frogs that died before completing tests)

The column names "exploration" and "boldness" are original names; the manuscript calls these the arena test and the emergence test, respectively.

### agg.wav, adv.wav, playback.wav

Contains the audio files used to create Figure 2, which shows the waveforms of an aggressive call, an advertisement call, and the playback stimulus.

- `agg.wav`: example aggressive call recorded during a playback trial
- `adv.wav`: example advertisement call recorded during a playback trial
- `playback.wav`: synthetic advertisement-call stimulus broadcast during playback trials

---

## Analysis scripts

Run each script with the working directory set to the repository folder (opening the `.Rproj` file does this).

### 01_behavior_analysis.R

All main statistical analyses, organized by table:

- Table 1 and Table S3: repeatability and variance components
- Table 2: comparisons of repeatable behaviors between expanded and historical populations
- Table 3: proportion of aggressive calls, including the mean ± SE by range reported in the Results
- Table S2: collection dates and test start times

### 02_trait_correlations.R

Correlation between body mass and SVL (Methods) and Spearman rank correlations among behavioral traits calculated from individual means (Table 4).

### 03_figures.R

Generates most figures presented in the manuscript using the processed data and statistical results.
Creates Figures 2, 4, 5 and S1
Figure 2 is drawn in the R graphics window and was edited in Adobe Illustrator.
Figure 1 (map) was made in QGIS and Figure 3 (arena schematic) in Adobe Illustrator (neither is produced by code).

---

## Software

Analyses were conducted in R version 4.6.1. The following packages were used (versions in parentheses):

survival (3.8-12), coxme (2.2-22), lme4 (2.0-6), glmmTMB (1.1.15.2), rptR (0.9.23), performance (0.18.2),
DHARMa (0.5.0), Hmisc (5.3-0), dplyr (1.2.1), tidyr (1.3.2), ggplot2 (4.0.5), ggpubr (1.0.0), tuneR (1.4.7),
and seewave (2.2.3).

---

## Reproducing the analyses

1. Download this repository.
2. Open the `.Rproj` file in RStudio, or set the working directory to the repository folder, so that the scripts can find the `data/` folder.
3. Install the packages listed under Software.
4. Run the scripts

```
01_behavior_analysis.R
02_trait_correlations.R
03_figures.R
```

---

## Contact

For questions regarding the data or analyses, please contact Owen Edwards (owenedwards@ou.edu)
