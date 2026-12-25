# R environments

Reported primary environment: R 4.6.0, lme4 2.0.1 and lmerTest 3.2.1. Revision scripts also use R 4.3.3, nlme 3.1-164, clubSandwich 0.7.0 and survival 3.5-8. Use separate environments where necessary. Dependencies include dplyr, tidyr, tibble, purrr, readr, readxl, janitor, stringr, lubridate, ggplot2, lcmm, geepack, pROC, timeROC, splines, brglm2 and their dependencies. Optional array processing used Bioconductor 3.18, minfi 1.48.0, FlowSorted.Blood.EPIC 2.6.0, IlluminaHumanMethylationEPICmanifest, IlluminaHumanMethylationEPICanno.ilm10b4.hg19 and quadprog. Python 3 helpers use pandas and NumPy. These are recorded versions and requirements, not a complete environment lock.

Static package references include FlowSorted.Blood.EPIC, IlluminaHumanMethylationEPICanno.ilm10b4.hg19, IlluminaHumanMethylationEPICmanifest, brglm2, clubSandwich, dplyr, geepack, ggplot2, janitor, lcmm, lme4, lmerTest, lubridate, minfi, nlme, pROC, purrr, quadprog, readr, readxl, splines, stats, stringr, survival, tibble, tidyr, timeROC. Check availability for each branch. R 4.3.3 was used for syntax checking. No model binaries or package installations are bundled.

Verification host loaded R 4.3.3, BiocVersion 3.18.1, Matrix 1.6-5, survival 3.5-8 and clubSandwich 0.7.0. pbkrtest is an additional dependency for Kenward–Roger checks. The targeted joint test specifies Satterthwaite.

The targeted checks used R 4.3.3, lme4 1.1-35.3, lmerTest 3.1-3, pbkrtest 0.5.2, survival 3.5-8, timeROC 0.4 and pec 2023.04.12. The historical primary environment above pertains to separate analyses.

## Local verification environment

The independent checks used R 4.3.3, survival 3.5-8, nlme 3.1-164 and clubSandwich 0.7.0. The lme4, lmerTest and timeROC branches were not available in that environment. The Python checks used Python 3.12 with NumPy, pandas, SciPy, Matplotlib and Pillow. Python 3.11 or later is needed for file_digest. Use a private writable TMPDIR without spaces and avoid R startup profiles.
