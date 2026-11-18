seeds 5 5
plain_ens false_lihc liver [0.001 0.286 0.515 0.663 0.78  0.862 0.913 0.952]
plain_ens conf_err_nonl liver [0.017 0.117 0.262 0.406 0.534 0.66  0.751 0.827]
admix_generic false_lihc liver [0.001 0.011 0.02  0.028 0.038 0.05  0.072 0.101]
admix_generic conf_err_nonl liver [0.021 0.026 0.028 0.032 0.035 0.039 0.046 0.056]
proposed false_lihc liver [0.001 0.002 0.002 0.003 0.005 0.008 0.01  0.017]
proposed conf_err_nonl liver [0.017 0.015 0.015 0.014 0.014 0.012 0.011 0.009]
plain Spleen [0.001 0.001 0.001 0.001 0.001 0.001 0.001 0.001]
plain Lung [0.001 0.    0.    0.    0.    0.    0.    0.   ]
plain Muscle [0.001 0.001 0.001 0.001 0.001 0.001 0.002 0.002]
plain_ens 0.3 full 0.663 markers imputed 0.559 random imputed 0.664 reduction vs random 0.157
plain_ens 0.5 full 0.862 markers imputed 0.795 random imputed 0.863 reduction vs random 0.078
admix_generic 0.3 full 0.028 markers imputed 0.019 random imputed 0.028 reduction vs random 0.328
admix_generic 0.5 full 0.05 markers imputed 0.033 random imputed 0.05 reduction vs random 0.344
proposed 0.3 full 0.003 markers imputed 0.003 random imputed 0.003 reduction vs random 0.037
proposed 0.5 full 0.008 markers imputed 0.007 random imputed 0.008 reduction vs random 0.058
RETRAIN no markers plain_ens [0.001 0.249 0.473 0.636 0.755 0.84  0.897 0.937]
RETRAIN no markers proposed [0.001 0.001 0.002 0.003 0.004 0.007 0.008 0.013]
n markers in input 21 [21, 21, 21, 21, 21]

## Reading against the pre-stated rules (RUN17_PLAN.md)
- Dose-response and specificity: SUPPORTED. Plain ensemble false-LIHC rises with liver fraction (0.29, 0.66, 0.86 at f = 0.1, 0.3, 0.5) and stays at about 0.001 to 0.002 for spleen, lung, muscle.
- Marker removal rule (at least half, versus random sets): NOT MET. Reduction versus random 16% at f = 0.3 and 8% at f = 0.5 (plain ensemble); retraining without markers changed little.
- Separation at f >= 0.3: MET (plain 0.66 against proposed 0.003 at f = 0.3).
- Caveat: proposed and generic models trained on liver mixtures from other donors, so this grid is partly in-distribution for them; the external cohorts carry the evidence.
