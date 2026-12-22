# MultiStudyScreening-Survival
Ultrahigh dimensional feature screening with right censored multi-study survival outcome

Usage of SCOV.R:

R package ``survival'' is needed.

If data from all studies are available, then directly call SCOV function.

Otherwise, 

1. call cross.within within each study to get associations between each feature and survival time measured by the proposed within-study self-normalized covariance statistics. This will return a vector containing covariance statistics for each feature.

2. Use the vectors obtained from all studies to create a list, the elements of which are vectors from each study.

3. call cross.aggregate.

Details of the output are included in the R file. A toy example is also included for illustration purpose.
