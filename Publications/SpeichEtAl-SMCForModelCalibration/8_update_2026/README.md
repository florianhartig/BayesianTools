# Update 2026: effect of the corrected mutation step on the results of the paper

The code used for the paper is commit 84980d1 (see the readme one folder up). Its
mutation step accepted moves with the posterior ratio instead of the ratio of the
intermediate (tempered) distribution, and it did not reorder the posterior values
after the last resampling. The scripts here run selected cases of the paper with
two builds of that commit: old (only the changes needed to run on current R) and
fixed (both errors corrected), see `paper-fix.sed`. Generated output goes to
`output/` (not committed).

## Multivariate normal case (paperCheck.R)

Paper case "multivariate normal" (3-d, correlated, prior U[-5, 5]),
1000 particles, 10 replicates, true marginal sd = 1. old = paper code
(only fix 1 of paper-fix.sed, needed to run on R >= 4.2), fixed = all fixes of
paper-fix.sed: corrected kernel (fix 2) and posterior values re-indexed after
the last resampling (fix 3; the paper code compared the last mutation steps
with the posterior of other particles). The differences below are the joint
effect of fixes 2 and 3, not of the kernel alone. R 4.6.2.

| a / gamma / S | sd old (t) | sd fixed | D old | D fixed | time old -> fixed |
|---|---|---|---|---|---|
| 0.5 / 0.1 / 2 | 1.014 (0.3) | 0.989 | 0.225 | 0.186 | 5 -> 6 s |
| 0.5 / 0.333 / 10 | 0.907 (-15) | 1.008 | 0.069 | 0.026 | 12 -> 23 s |
| 0.75 / 0.5 / 20 | 0.983 (-2.0) | 0.997 | 0.035 | 0.028 | 25 -> 77 s |
| 0.9 / 0.1 / 30 | 0.894 (-5.4) | 0.994 | 0.085 | 0.031 | 55 -> 225 s |
| 0.9 / 0.333 / 10 | 0.951 (-5.7) | 1.007 | 0.045 | 0.030 | 24 -> 71 s |

The paper code underestimates the posterior sd by up to 11 %; the fixed kernel
is unbiased and has smaller D in all settings, but needs more time (more
tempering iterations, because the particles are no longer pulled towards the
posterior during mutation). The paper's qualitative conclusions on settings
(more mutation steps help) hold for the fixed code; absolute run times and
distances in the paper's MVN results differ.

## VSEM case (vsemCheck.R)

Paper case VSEMa (6 parameters + error sd), N = 5000,
5 replicates, settings a x gamma x S = {0.5, 0.9} x {0.1, 0.333} x {2, 10}.
Reference: DEzs, 3 x 3e5 iterations (multivariate psrf 1.01). Both builds with
fix 4 of paper-fix.sed (NA acceptances are rejections; in the fix build they
stopped the run at a debug print). sdRatio = mean over parameters of
sd(SMC) / sd(reference).

| a / gamma / S | sdRatio old | sdRatio fixed | D old | D fixed | time old -> fixed |
|---|---|---|---|---|---|
| 0.5 / 0.1 / 2 | 0.848 | 0.890 | 0.283 | 0.264 | 34 -> 43 s |
| 0.5 / 0.1 / 10 | 0.887 | 0.981 | 0.155 | 0.080 | 104 -> 153 s |
| 0.5 / 0.333 / 2 | 0.915 | 0.960 | 0.215 | 0.203 | 31 -> 28 s |
| 0.5 / 0.333 / 10 | 0.903 | 1.004 | 0.104 | 0.057 | 72 -> 126 s |
| 0.9 / 0.1 / 2 | 0.852 | 0.992 | 0.240 | 0.147 | 71 -> 91 s |
| 0.9 / 0.1 / 10 | 0.880 | 0.997 | 0.131 | 0.050 | 195 -> 420 s |
| 0.9 / 0.333 / 2 | 0.882 | 0.986 | 0.140 | 0.082 | 60 -> 70 s |
| 0.9 / 0.333 / 10 | 0.902 | 1.003 | 0.109 | 0.038 | 145 -> 335 s |

With the paper code, the posterior sd is 8-15 % too small in all settings; with
the fixes, it is within 2 % for S = 10 and D is about halved, at up to 2.3x the
run time. The qualitative statements of the paper for VSEM hold: quality
improves with S and with gamma; D of the fixed SMC (>= 0.038 here) is still far
above the D < 0.01 the paper reports for DEzs (not recomputed here), so SMC still
does not outperform MCMC for VSEM. D values are relative to this reference and
not directly comparable with the paper's figures. 3-PGN not rechecked.

