# Cooling intervals and local stress differences

With Python, NumPy and pandas installed, run the following command from Companion. Choose an output directory that does not yet exist.

    python -B Deposition/compare.py reconstructed

The calculation reads the plate20_contact mesh listed in Portable_Weld_Replay/cases.json, the thermal history in Enclosure/Complement/Growth and the stress extrema in Enclosure/Complement/Results/GrowthSplit.csv. The reference tables in results use Python 3.12.16, NumPy 2.3.5 and pandas 3.0.1.

## Thermal samples

Each record in intervals.csv spans two consecutive retained states during interpass or final cooling. The element temperature is the arithmetic mean of its eight nodal temperatures after the 16 K offset in growth_model.m. Only the parent plate and passes deposited by the interval end enter the spatial maximum. The reported element maximizes the signed temperature decrease from start to end. Frame numbers index the saved states within a step. Times are in seconds. cooling.csv contains the eight final intervals. The samples characterize the imposed temperature history at its recorded resolution.

## Stress extrema

All stress entries are in MPa. The signed difference is prediction minus target. E, R and F denote Endpoint, Reference and Fine with 173, 243 and 383 scheduled steps, respectively. Component codes 1 through 6 represent 11, 22, 33, 12, 13 and 23. Point identifies the integration point. Deposit gives the deposition batch, with zero for the parent plate. Total sums the unbalanced, plastic and birth contributions at the point and component attaining the largest absolute difference (Peak).

- release.csv lists all seven comparisons at release.
- peak_paths.csv tracks three pairs from the end of heating (event 375) through final cooling (376–383) and release (384). The temperature decrease refers to the same element at both ends of each cooling interval. Release retains the last temperature field and advances the event clock by one second.
- coincident.csv retains events where E minus F and R minus F attain their absolute maxima at the same point and component. Subtracting their signed values gives E minus R at this location. The same subtraction applies to each projected contribution because the domain and constraints coincide within the event. The column location_gap gives the global E minus R peak less the local magnitude. The column peak_gain gives the increase in the global peak when the target changes from R to F. For reinforcing signed contributions, this gain equals the magnitude of the R minus F increment less location_gap.
