# Statistical checks (bootstrap over genera, paired sign-flip tests)

Bootstrap resamples = 20000, percentile 95% CI; paired test = two-sided sign-flip permutation test of the per-genus mean difference (exact for n<=14, 40k random for larger n). All numbers computed from `results/*.json`.


## A. 27/7 split (2 kb), 7 holdout genera

| Task | Method | mean | 95% CI | worst genus |
|---|---|---|---|---|
| T1 | frozen | 0.875 | [0.821, 0.920] | 0.736 (Acinetobacter) |
| T1 | v4 (2 seeds avg) | 0.859 | [0.820, 0.899] | 0.778 (Acinetobacter) |
| T1 | v4 genus-filtered (2 seeds avg) | 0.873 | [0.835, 0.911] | 0.790 (Acinetobacter) |
| T2 | frozen | 0.845 | [0.796, 0.906] | 0.771 (Staphylococcus) |
| T2 | v4 (2 seeds avg) | 0.944 | [0.923, 0.967] | 0.914 (Staphylococcus) |
| T2 | v4 genus-filtered (2 seeds avg) | 0.854 | [0.817, 0.905] | 0.787 (Acinetobacter) |
| T3 | frozen | 0.775 | [0.726, 0.827] | 0.678 (Acinetobacter) |
| T3 | v4 (2 seeds avg) | 0.835 | [0.786, 0.878] | 0.728 (Enterococcus) |
| T3 | v4 genus-filtered (2 seeds avg) | 0.798 | [0.757, 0.843] | 0.721 (Enterococcus) |

### Paired contrasts, 27/7 split (2 kb)

| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |
|---|---|---|---|---|---|
| T1 | v4 unfiltered − frozen | -0.017 | [-0.065, +0.019] | 0.703 | 3/7 |
| T1 | v4 filtered − frozen | -0.002 | [-0.028, +0.023] | 0.828 | 4/7 |
| T1 | v4 filtered − v4 unfiltered | +0.014 | [-0.006, +0.041] | 0.391 | 4/7 |
| T2 | v4 unfiltered − frozen | +0.099 | [+0.060, +0.132] | 0.031 | 6/7 |
| T2 | v4 filtered − frozen | +0.009 | [-0.012, +0.032] | 0.469 | 5/7 |
| T2 | v4 filtered − v4 unfiltered | -0.090 | [-0.113, -0.060] | 0.016 | 0/7 |
| T3 | v4 unfiltered − frozen | +0.060 | [+0.012, +0.111] | 0.062 | 6/7 |
| T3 | v4 filtered − frozen | +0.022 | [-0.009, +0.051] | 0.219 | 5/7 |
| T3 | v4 filtered − v4 unfiltered | -0.037 | [-0.067, -0.008] | 0.078 | 1/7 |

## B. Wide leave-one-genus-out (2 kb)

| Task | Method | n genera | mean | 95% CI | worst |
|---|---|---|---|---|---|
| T1 | frozen | 27 | 0.874 | [0.841, 0.902] | 0.629 (Bacteroides) |
| T1 | v3 (512) | 27 | 0.874 | [0.837, 0.907] | 0.562 (Bacteroides) |
| T1 | v4 seed0 | 27 | 0.878 | [0.847, 0.906] | 0.608 (Bacteroides) |
| T1 | v4 seed1 | 27 | 0.873 | [0.840, 0.902] | 0.612 (Bacteroides) |
| T1 | v4 filtered seed0 | 27 | 0.877 | [0.849, 0.902] | 0.651 (Neisseria) |
| T1 | v4 filtered seed1 | 27 | 0.847 | [0.815, 0.877] | 0.628 (Bacteroides) |
| T1 | v4 random-subset seed0 | 27 | 0.877 | [0.841, 0.909] | 0.639 (Edwardsiella) |
| T1 | v4 random-subset seed1 | 27 | 0.874 | [0.847, 0.899] | 0.680 (Bacteroides) |
| T2 | frozen | 14 | 0.864 | [0.826, 0.899] | 0.718 (Clostridium) |
| T2 | v3 (512) | 14 | 0.875 | [0.828, 0.914] | 0.628 (Borreliella) |
| T2 | v4 seed0 | 14 | 0.948 | [0.923, 0.969] | 0.837 (Clostridium) |
| T2 | v4 seed1 | 14 | 0.949 | [0.925, 0.969] | 0.839 (Clostridium) |
| T2 | v4 filtered seed0 | 14 | 0.898 | [0.868, 0.927] | 0.781 (Acinetobacter) |
| T2 | v4 filtered seed1 | 14 | 0.909 | [0.881, 0.937] | 0.827 (Staphylococcus) |
| T2 | v4 random-subset seed0 | 14 | 0.912 | [0.888, 0.938] | 0.837 (Clostridium) |
| T2 | v4 random-subset seed1 | 14 | 0.926 | [0.906, 0.946] | 0.836 (Enterococcus) |
| T3 | frozen | 22 | 0.813 | [0.756, 0.860] | 0.390 (Limosilactobacillus) |
| T3 | v3 (512) | 22 | 0.807 | [0.763, 0.845] | 0.481 (Limosilactobacillus) |
| T3 | v4 seed0 | 22 | 0.860 | [0.835, 0.886] | 0.749 (Clostridium) |
| T3 | v4 seed1 | 22 | 0.861 | [0.824, 0.894] | 0.608 (Limosilactobacillus) |
| T3 | v4 filtered seed0 | 22 | 0.815 | [0.778, 0.851] | 0.636 (Bacillus) |
| T3 | v4 filtered seed1 | 22 | 0.829 | [0.792, 0.864] | 0.646 (Bacillus) |
| T3 | v4 random-subset seed0 | 22 | 0.824 | [0.794, 0.853] | 0.694 (Borreliella) |
| T3 | v4 random-subset seed1 | 22 | 0.850 | [0.818, 0.882] | 0.748 (Bacillus) |

### Paired contrasts, wide 2 kb (common genera)

| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |
|---|---|---|---|---|---|
| T1 | v3 − frozen | -0.000 | [-0.018, +0.018] | 0.975 | 15/27 |
| T1 | v4 (2 seeds avg) − frozen | +0.001 | [-0.011, +0.015] | 0.856 | 14/27 |
| T1 | v4 filtered (2 seeds avg) − frozen | -0.012 | [-0.027, +0.003] | 0.125 | 11/27 |
| T1 | v4 unfiltered − v4 filtered | +0.013 | [-0.002, +0.028] | 0.097 | 18/27 |
| T2 | v3 − frozen | +0.011 | [-0.022, +0.044] | 0.535 | 7/14 |
| T2 | v4 (2 seeds avg) − frozen | +0.084 | [+0.062, +0.107] | 0.000 | 14/14 |
| T2 | v4 filtered (2 seeds avg) − frozen | +0.040 | [+0.004, +0.077] | 0.063 | 9/14 |
| T2 | v4 unfiltered − v4 filtered | +0.044 | [+0.020, +0.069] | 0.006 | 11/14 |
| T3 | v3 − frozen | -0.006 | [-0.028, +0.017] | 0.646 | 10/22 |
| T3 | v4 (2 seeds avg) − frozen | +0.048 | [+0.018, +0.085] | 0.002 | 16/22 |
| T3 | v4 filtered (2 seeds avg) − frozen | +0.009 | [-0.018, +0.045] | 0.733 | 11/22 |
| T3 | v4 unfiltered − v4 filtered | +0.039 | [+0.023, +0.054] | 0.000 | 17/22 |

### Wide 2 kb, filtered adapter split: zero-shot genera vs in-corpus genera

| Task | Subset | n | frozen mean | filtered mean | Δ | 95% CI | p |
|---|---|---|---|---|---|---|---|
| T1 | zero-shot (holdout) | 6 | 0.880 | 0.872 | -0.008 | [-0.026, +0.010] | 0.500 |
| T1 | in-corpus | 21 | 0.873 | 0.859 | -0.013 | [-0.031, +0.005] | 0.174 |
| T2 | zero-shot (holdout) | 7 | 0.872 | 0.865 | -0.007 | [-0.040, +0.038] | 0.797 |
| T2 | in-corpus | 7 | 0.855 | 0.942 | +0.087 | [+0.051, +0.125] | 0.016 |
| T3 | zero-shot (holdout) | 7 | 0.830 | 0.803 | -0.027 | [-0.060, +0.009] | 0.203 |
| T3 | in-corpus | 15 | 0.805 | 0.831 | +0.026 | [-0.005, +0.071] | 0.230 |

## C. Wide leave-one-genus-out at 500 bp (v3 vs frozen)

| Task | Method | n genera | mean | 95% CI | worst |
|---|---|---|---|---|---|
| T1 | frozen | 39 | 0.857 | [0.835, 0.878] | 0.631 (Borreliella) |
| T1 | v3 seed0 | 39 | 0.849 | [0.825, 0.871] | 0.622 (Borrelia) |
| T1 | v3 seed1 | 39 | 0.854 | [0.831, 0.875] | 0.644 (Xanthomonas) |
| T2 | frozen | 23 | 0.860 | [0.823, 0.894] | 0.661 (Limosilactobacillus) |
| T2 | v3 seed0 | 23 | 0.892 | [0.865, 0.917] | 0.743 (Limosilactobacillus) |
| T2 | v3 seed1 | 23 | 0.886 | [0.858, 0.913] | 0.726 (Limosilactobacillus) |
| T3 | frozen | 34 | 0.734 | [0.704, 0.762] | 0.430 (Mycolicibacterium) |
| T3 | v3 seed0 | 34 | 0.717 | [0.696, 0.738] | 0.602 (Staphylococcus) |
| T3 | v3 seed1 | 34 | 0.713 | [0.685, 0.739] | 0.512 (Mycolicibacterium) |

| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |
|---|---|---|---|---|---|
| T1 | v3 seed0 − frozen | -0.008 | [-0.027, +0.009] | 0.408 | 19/39 |
| T1 | v3 seed1 − frozen | -0.004 | [-0.018, +0.011] | 0.630 | 20/39 |
| T2 | v3 seed0 − frozen | +0.032 | [+0.009, +0.055] | 0.015 | 16/23 |
| T2 | v3 seed1 − frozen | +0.026 | [+0.009, +0.044] | 0.007 | 14/23 |
| T3 | v3 seed0 − frozen | -0.017 | [-0.039, +0.006] | 0.154 | 14/34 |
| T3 | v3 seed1 − frozen | -0.022 | [-0.044, +0.000] | 0.064 | 12/34 |

## D. Corpus-size control: random 701-plasmid subset (2 kb, holdout genera kept)

| Task | Method | mean | 95% CI | worst genus |
|---|---|---|---|---|
| T1 | frozen | 0.875 | [0.822, 0.920] | 0.736 (Acinetobacter) |
| T1 | v4 random-subset (2 seeds avg) | 0.865 | [0.809, 0.914] | 0.725 (Acinetobacter) |
| T2 | frozen | 0.845 | [0.795, 0.906] | 0.771 (Staphylococcus) |
| T2 | v4 random-subset (2 seeds avg) | 0.918 | [0.897, 0.938] | 0.868 (Enterococcus) |
| T3 | frozen | 0.775 | [0.726, 0.827] | 0.678 (Acinetobacter) |
| T3 | v4 random-subset (2 seeds avg) | 0.823 | [0.781, 0.869] | 0.743 (Acinetobacter) |

### Paired contrasts, 27/7 split (2 kb): random-subset control

| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |
|---|---|---|---|---|---|
| T1 | random-subset − frozen | -0.011 | [-0.047, +0.018] | 0.641 | 2/7 |
| T1 | random-subset − v4 unfiltered | +0.006 | [-0.018, +0.027] | 0.688 | 4/7 |
| T1 | random-subset − v4 filtered | -0.008 | [-0.035, +0.019] | 0.578 | 3/7 |
| T2 | random-subset − frozen | +0.073 | [+0.025, +0.111] | 0.031 | 6/7 |
| T2 | random-subset − v4 unfiltered | -0.026 | [-0.038, -0.014] | 0.016 | 0/7 |
| T2 | random-subset − v4 filtered | +0.064 | [+0.026, +0.096] | 0.031 | 6/7 |
| T3 | random-subset − frozen | +0.047 | [+0.035, +0.058] | 0.016 | 7/7 |
| T3 | random-subset − v4 unfiltered | -0.012 | [-0.061, +0.033] | 0.719 | 3/7 |
| T3 | random-subset − v4 filtered | +0.025 | [+0.001, +0.053] | 0.125 | 5/7 |

### Wide 2 kb: random-subset control

| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |
|---|---|---|---|---|---|
| T1 | random-subset − frozen | +0.001 | [-0.016, +0.021] | 0.892 | 14/27 |
| T1 | random-subset − v4 unfiltered | +0.000 | [-0.012, +0.012] | 0.989 | 15/27 |
| T1 | random-subset − v4 filtered | +0.013 | [+0.000, +0.028] | 0.070 | 16/27 |
| T1 | v4 unfiltered − v4 filtered | +0.013 | [-0.002, +0.028] | 0.096 | 18/27 |
| T2 | random-subset − frozen | +0.055 | [+0.032, +0.080] | 0.001 | 12/14 |
| T2 | random-subset − v4 unfiltered | -0.029 | [-0.039, -0.018] | 0.001 | 1/14 |
| T2 | random-subset − v4 filtered | +0.015 | [-0.008, +0.038] | 0.217 | 9/14 |
| T2 | v4 unfiltered − v4 filtered | +0.044 | [+0.019, +0.068] | 0.006 | 11/14 |
| T3 | random-subset − frozen | +0.024 | [-0.005, +0.063] | 0.233 | 12/22 |
| T3 | random-subset − v4 unfiltered | -0.024 | [-0.041, -0.008] | 0.012 | 7/22 |
| T3 | random-subset − v4 filtered | +0.015 | [-0.006, +0.036] | 0.179 | 12/22 |
| T3 | v4 unfiltered − v4 filtered | +0.039 | [+0.023, +0.054] | 0.000 | 17/22 |
