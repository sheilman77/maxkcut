> **Historical record.** The edition and page references in this file belong to the earlier proof package. For the current manuscript and checks, see the top-level README.

# Verification record

The distinction between the two kinds of evidence matters here. Recomputing the agreement of the regular simplex checks the number in the table. Establishing its optimality requires the comparison with every competitor, including the analytic arguments that reduce this infinite-dimensional problem to the numerical inequalities.

## Checks for the 299-page edition

The standalone source and the modular source were compiled separately. The page text and bookmarks agree. The build retained all 393 LaTeX labels from the earlier chapters and checked 343 section and subsection numbers against their link destinations. The final log has no unresolved references or overfull boxes.

The table check compared 48 printed ratios and five finer enclosures with the saved rational endpoints and checked the five bounds on page 3. The width comparison tested all 615 stored entries against the saved finer calculation. The Python, shell and C++ syntax checks were repeated. The numerical code, input data and older run records were compared byte for byte with the 363-page package. This editorial check did not regenerate the underlying integrations or repeat the full numerical run.

## The five cut endpoints

Page 3 defines the trace loss D and the trace-free norm N. For an assignment with agreement no larger than the regular assignment, the following bounds must fit inside the range covered by the transfer estimates.

| k | Consequence | Covered range | Chapters |
| --- | --- | --- | --- |
| 5 | D < .01654 | D ≤ .01654 | F, L, A, F5 |
| 6 | D ≤ .01243720024 | D ≤ .01270 | L, F67 |
| 7 | N < .1067 | N ≤ .10735 | L, F67 |
| 8 | D < .000227942 | D ≤ .000397 | F8, L |
| 9 | D < .000152375 | D ≤ .000274 | F9, L |

The letter N in the seven-label row is essential. F67 uses a normalized Gram estimate and a fourth moment bound. It also uses the tilted rectangle estimate in F8. The narrow overlaps are the reason for keeping the full precision of intermediate data. The results for the open interval in group 5 assume the endpoint comparisons.

## Runs for the previous 363-page edition

The records of the previous computations and the previous PDF build are under `verification/revision/`. Some drivers write detailed records in temporary subdirectories and report the result in the combined output. Parallel output can interleave.

| Record | Scope |
| --- | --- |
| `summary.log` | Both ratio computations, width table comparison, final endpoint tests from saved data, global estimates for both signs, first-moment and large-label checks. |
| `cap5.log`, `center7.log` | Regenerated five-label cap computation and the two centered seven-label estimates. |
| `extensions.log` | Parallel run including the local tests, three-label comparisons and four-label extensions. |
| `bcompact.log` | Separate repeat of the four-label scalar subdivision with the final duplicate-row guard. |
| `tetrahedron.log` | Endpoint driver, independent operator, Gram and scalar checks, then an independent four-process run of the 48 shifted positive-definiteness checks on the same regenerated input tables. |
| `k51-91.log` | Full run of the 41 comparisons in `base/big`. |
| `syntax.log`, `typeset.log` | Source syntax checks and the chapter-by-chapter PDF build. |

The extension run began before the last input validation changes. The final versions of the ratio and width comparisons and the two endpoint command-line checks were exercised by the summary run. The added scalar input guard was exercised in the separate four-label calculation. Logs elsewhere in the tree include earlier calculations and reference data. They are retained for comparison or as checker inputs.

The endpoint tests covered 153, 587 and 720 intermediate strips at five, six and seven labels, respectively. The five-label cap run reported a largest upper bound of .0165318439. The seven-label global exclusion used 133 boxes. The eight- and nine-label bounds in the table round up the upper endpoints of the final balls.

For the negative local comparison the seven angular runs covered 61, 37, 762, 587, 130, 61 and 37 pieces, in addition to the 66 parameter strips. The positive local runs covered 460 and 297 pieces. The corrected three-label tail check covers 576 panels from 9.5 to 14. The last two sets of three-label correlation tests cover 85 and 36 intervals through 4/5. The four-label extensions use 192 negative and 48 positive matrix tests. The separate tetrahedral audit checks 48 matrices after subtracting 10⁻⁸ times the identity in reduced coordinates.

The checks for 16 through 50 included the final comparisons with stored width data. For the larger ranges we also checked the 460 stored blocks and recurrence, and the estimates at the boundary of the infinite range. The five large-label extension scripts were run with saved inputs.

## Width precision check

The 128-bit computation matches the three saved tables for 51 through 91 labels. With 192 bits on the same grid the lower endpoint for coefficient B at 52, 67 and 80 was one unit of 10⁻¹⁰ lower. Interval enclosures computed at different precisions need not be nested. The earlier failed direct comparison is retained in `verification/width/audit-higher.log`. Using twice as many integration panels at 192 bits gave a strictly stronger bound for all 615 entries. The smallest gain was .0002149339. The rational comparison with those saved refined tables runs in all three modes. This sensitivity calculation is independent of the five cut endpoints.

## Remaining review

The previous revision did not regenerate every upstream table or run the entire `full` chain from scratch. The full driver is included for that purpose. The audit of matrix positivity shares the underlying moment data. Syntax checks do not check the numerical arguments.

The main mathematical review points are the Gaussian transfer bounds, the passage from continuous parameter ranges to the checked subdivisions, and the error allowances in floating-point integrations. The continuation results also use compactness in varying dimensions. In particular the new finite-coordinate test argument in C3 should be checked independently. It is unnecessary for the hardness reduction.

The external Gaussian comparisons, the reduction from Unique Games and the cited complexity theorem remain external mathematical inputs. No automated check in this package verifies those results or provides a formal proof of the manuscript.
