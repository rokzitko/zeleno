# Operation index

Follow a link to the physical problem, derivation and expected results.
The columns identify direct calls in each language, including numerical checks.
`Type()` denotes evaluation of a callable object. A dash means no indexed call
in that language. Constructors, accessors and individual options are excluded.

`tools/example_coverage.py` traces Python calls during execution. It identifies
explicit C++ calls on named, typed objects and optional TRIQS calls in source.
`examples/check.py` compares numerical results separately.

## Functions

| Operation | C++ | Python |
|------------------------------------|---------------------------|---------------------------|
| `adaptive_broaden` | [nrg-adaptive](nrg-adaptive/) | [nrg-adaptive](nrg-adaptive/) |
| `adaptive_convolve` | [nrg-adaptive](nrg-adaptive/) | [nrg-adaptive](nrg-adaptive/) |
| `band_root` | [band-shapes](band-shapes/) | — |
| `bath_pole` | [bath-pole](bath-pole/), [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `bath_poles` | [gapped-bands](gapped-bands/), [pole-separation](pole-separation/) | [gapped-bands](gapped-bands/), [pole-separation](pole-separation/) |
| `bin_poles` | [resolution](resolution/) | [resolution](resolution/) |
| `broaden` | [broaden-lines](broaden-lines/), [resolution](resolution/) | [broaden-lines](broaden-lines/), [resolution](resolution/) |
| `chain` | [band-shapes](band-shapes/) | [band-shapes](band-shapes/) |
| `compare_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `completed_boson_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `completed_imaginary_time` | [spectral-tail](spectral-tail/) | [spectral-tail](spectral-tail/) |
| `completed_occupation` | [spectral-tail](spectral-tail/) | [spectral-tail](spectral-tail/) |
| `completed_transform` | [resolution](resolution/), [spectral-tail](spectral-tail/) | [resolution](resolution/), [spectral-tail](spectral-tail/) |
| `contour_dyson` | [contour](contour/), [memory](memory/) | [contour](contour/), [memory](memory/) |
| `damping` | [matrix](matrix/), [matrix-orbitals](matrix-orbitals/) | [matrix](matrix/), [matrix-orbitals](matrix-orbitals/) |
| `diagnose_cancellation` | [dyson-grid](dyson-grid/), [hybridization](hybridization/) | [dyson-grid](dyson-grid/), [hybridization](hybridization/) |
| `diagnose_conditioning` | [matrix-bath](matrix-bath/), [matrix-dyson](matrix-dyson/) | [matrix-bath](matrix-bath/), [matrix-dyson](matrix-dyson/) |
| `diagnose_equal_time` | [wigner](wigner/) | [wigner](wigner/) |
| `diagnose_fdt` | [fluctuation](fluctuation/) | [fluctuation](fluctuation/) |
| `diagnose_fermion` | [mixed-spectrum](mixed-spectrum/), [nrg-observables](nrg-observables/), [read-spectrum](read-spectrum/) | [mixed-spectrum](mixed-spectrum/), [nrg-observables](nrg-observables/), [read-spectrum](read-spectrum/) |
| `diagnose_jump` | [density-tau](density-tau/), [moment-convergence](moment-convergence/) | [density-tau](density-tau/), [moment-convergence](moment-convergence/) |
| `diagnose_low_energy` | [low-energy](low-energy/), [measured-sigma](measured-sigma/) | [low-energy](low-energy/), [measured-sigma](measured-sigma/) |
| `diagnose_memory` | [memory](memory/) | [memory](memory/) |
| `diagnose_quench` | [quench](quench/) | [quench](quench/) |
| `diagnose_thermal_mesh` | [thermal-mesh](thermal-mesh/) | [thermal-mesh](thermal-mesh/) |
| `diagnose_window` | [wigner](wigner/) | [wigner](wigner/) |
| `dyson` | [bethe-step](bethe-step/), [dyson-grid](dyson-grid/), [fluctuation](fluctuation/) | [bethe-step](bethe-step/), [dyson-grid](dyson-grid/), [fluctuation](fluctuation/) |
| `fermi` | [contour](contour/), [fluctuation](fluctuation/) | [contour](contour/), [fluctuation](fluctuation/) |
| `fit_tail` | [matrix-dyson](matrix-dyson/) | [matrix-dyson](matrix-dyson/) |
| `format_report` | — | [dyson-grid](dyson-grid/), [low-energy](low-energy/) |
| `fourier` | [memory](memory/) | [memory](memory/) |
| `from_triqs` | — | [triqs](triqs/) |
| `hilbert` | [band-shapes](band-shapes/) | [band-shapes](band-shapes/) |
| `hybridization` | [bethe-step](bethe-step/), [hybridization](hybridization/) | [bethe-step](bethe-step/), [hybridization](hybridization/) |
| `improved_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `iw_to_tau` | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/) | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/) |
| `iw_to_tau_moments` | [moment-convergence](moment-convergence/), [oscillator](oscillator/) | [moment-convergence](moment-convergence/), [oscillator](oscillator/) |
| `jackknife` | [bath-pole](bath-pole/), [fit-errors](fit-errors/), [jackknife](jackknife/) | [jackknife](jackknife/) |
| `jackknife_bath_pole` | — | [bath-pole](bath-pole/) |
| `jackknife_mean` | — | [fit-errors](fit-errors/), [gap-test](gap-test/) |
| `kramers_kronig` | [kk-grid](kk-grid/), [kramers-kronig](kramers-kronig/) | [kk-grid](kk-grid/), [kramers-kronig](kramers-kronig/) |
| `langreth` | [memory](memory/) | [memory](memory/) |
| `lattice_hybridization` | [bethe-step](bethe-step/), [hybridization](hybridization/) | [bethe-step](bethe-step/), [hybridization](hybridization/) |
| `low_energy` | [fit-errors](fit-errors/), [low-energy](low-energy/) | [fit-errors](fit-errors/) |
| `low_energy_secant` | [low-energy](low-energy/) | [low-energy](low-energy/) |
| `matrix_bath_poles` | [matrix-coincidence](matrix-coincidence/), [matrix-poles](matrix-poles/) | [matrix-coincidence](matrix-coincidence/), [matrix-poles](matrix-poles/) |
| `matrix_completed_boson_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_completed_imaginary_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_completed_occupation` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_completed_transform` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_dyson` | [matrix-dyson](matrix-dyson/), [matrix-orbitals](matrix-orbitals/) | [matrix-dyson](matrix-dyson/), [matrix-orbitals](matrix-orbitals/) |
| `matrix_hybridization` | [matrix-bath](matrix-bath/) | [matrix-bath](matrix-bath/) |
| `matrix_improved_self_energy` | [matrix-dyson](matrix-dyson/) | [matrix-dyson](matrix-dyson/) |
| `matrix_lattice_hybridization` | [matrix-bath](matrix-bath/) | [matrix-bath](matrix-bath/) |
| `matrix_self_energy` | [matrix-dyson](matrix-dyson/) | [matrix-dyson](matrix-dyson/) |
| `matsubara` | [moment-convergence](moment-convergence/) | [moment-convergence](moment-convergence/) |
| `matsubara_grid` | [bethe-step](bethe-step/), [density-iw](density-iw/), [hubbard-atom](hubbard-atom/), [oscillator](oscillator/), [sampled](sampled/) | [bethe-step](bethe-step/), [density-iw](density-iw/), [hubbard-atom](hubbard-atom/), [oscillator](oscillator/), [sampled](sampled/) |
| `matsubara_values` | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/) | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/) |
| `nambu_rotate` | [matrix-nambu](matrix-nambu/) | [matrix-nambu](matrix-nambu/) |
| `nrg_broaden` | [nrg-crossover](nrg-crossover/), [nrg-observables](nrg-observables/) | [nrg-crossover](nrg-crossover/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/) |
| `nrg_broaden_file` | [nrg-files](nrg-files/) | [nrg-files](nrg-files/) |
| `nrg_convolve` | [thermal-mesh](thermal-mesh/) | [thermal-mesh](thermal-mesh/) |
| `project_damping` | [matrix](matrix/) | [matrix](matrix/) |
| `propagate` | — | [fit-errors](fit-errors/) |
| `propagate_dyson` | — | [fit-errors](fit-errors/) |
| `propagate_low_energy` | — | [fit-errors](fit-errors/) |
| `propagate_transform` | — | [gap-test](gap-test/) |
| `read_archive` | — | [triqs](triqs/) |
| `read_bins` | — | [nrg-files](nrg-files/) |
| `read_density` | — | [bethe-step](bethe-step/), [density-iw](density-iw/), [density-tau](density-tau/), [gapped-bands](gapped-bands/), [read-spectrum](read-spectrum/), [retarded](retarded/) |
| `read_gf` | [sampled](sampled/) | [sampled](sampled/) |
| `read_nrg_h5` | — | [nrg-files](nrg-files/) |
| `read_table` | [band-shapes](band-shapes/), [batch](batch/), [bath-pole](bath-pole/), [bethe-step](bethe-step/), [broaden-lines](broaden-lines/), [contour](contour/), [density-iw](density-iw/), [density-tau](density-tau/), [dyson-grid](dyson-grid/), [estimator-comparison](estimator-comparison/), [fit-errors](fit-errors/), [fluctuation](fluctuation/), [gap-test](gap-test/), [gapped-bands](gapped-bands/), [hubbard-atom](hubbard-atom/), [hybridization](hybridization/), [iw-roundtrip](iw-roundtrip/), [jackknife](jackknife/), [kk-grid](kk-grid/), [kramers-kronig](kramers-kronig/), [low-energy](low-energy/), [matrix](matrix/), [matrix-bath](matrix-bath/), [matrix-coincidence](matrix-coincidence/), [matrix-dyson](matrix-dyson/), [matrix-nambu](matrix-nambu/), [matrix-orbitals](matrix-orbitals/), [matrix-poles](matrix-poles/), [matrix-thermal](matrix-thermal/), [measured-sigma](measured-sigma/), [memory](memory/), [mixed-spectrum](mixed-spectrum/), [moment-convergence](moment-convergence/), [nrg-adaptive](nrg-adaptive/), [nrg-crossover](nrg-crossover/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/), [oscillator](oscillator/), [pole-separation](pole-separation/), [quench](quench/), [read-spectrum](read-spectrum/), [reconstruction](reconstruction/), [resolution](resolution/), [resonant-level](resonant-level/), [retarded](retarded/), [spectral-tail](spectral-tail/), [thermal-edge](thermal-edge/), [thermal-mesh](thermal-mesh/), [weighted-band](weighted-band/), [wigner](wigner/) | — |
| `read_tdnrg` | — | [quench](quench/) |
| `reconstruct_matrix_spectrum` | [matrix-nambu](matrix-nambu/) | [matrix-nambu](matrix-nambu/) |
| `reconstruct_spectrum` | [reconstruction](reconstruction/) | [reconstruction](reconstruction/) |
| `report_dict` | — | [mixed-spectrum](mixed-spectrum/) |
| `resolution_scan` | — | [resolution](resolution/) |
| `scan_low_energy` | [low-energy](low-energy/), [measured-sigma](measured-sigma/) | [low-energy](low-energy/), [measured-sigma](measured-sigma/) |
| `scan_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `self_energy` | [dyson-grid](dyson-grid/), [fit-errors](fit-errors/), [fluctuation](fluctuation/) | [dyson-grid](dyson-grid/), [fluctuation](fluctuation/) |
| `semicircle` | [band-shapes](band-shapes/), [bethe-step](bethe-step/) | [band-shapes](band-shapes/), [bethe-step](bethe-step/) |
| `separate_bath_poles` | [pole-separation](pole-separation/) | [pole-separation](pole-separation/) |
| `separate_matrix_bath_poles` | [matrix-poles](matrix-poles/) | [matrix-poles](matrix-poles/) |
| `spectral_distance` | [gap-test](gap-test/) | [gap-test](gap-test/) |
| `spectral_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `suppression` | [gap-test](gap-test/) | [gap-test](gap-test/) |
| `tau_to_iw` | [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/), [oscillator](oscillator/) | [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/), [oscillator](oscillator/) |
| `thermal_convolve` | [thermal-mesh](thermal-mesh/) | [thermal-mesh](thermal-mesh/) |
| `to_triqs` | — | [triqs](triqs/) |
| `truncate_memory` | [memory](memory/) | [memory](memory/) |
| `volterra` | [memory](memory/) | [memory](memory/) |
| `write_archive` | — | [triqs](triqs/) |
| `write_gf` | [sampled](sampled/) | [sampled](sampled/) |
| `z_average` | [nrg-crossover](nrg-crossover/), [nrg-observables](nrg-observables/) | [nrg-crossover](nrg-crossover/), [nrg-observables](nrg-observables/) |

## Methods

| Operation | C++ | Python |
|------------------------------------|---------------------------|---------------------------|
| `AdaptiveRun.validate` | [nrg-files](nrg-files/) | [nrg-adaptive](nrg-adaptive/) |
| `ImaginaryTimeGF.to_iw` | [sampled](sampled/) | [sampled](sampled/) |
| `Jackknife.covariance` | — | [bath-pole](bath-pole/), [fit-errors](fit-errors/) |
| `Keldysh()` | [memory](memory/) | [contour](contour/), [memory](memory/) |
| `Keldysh.occupation` | [wigner](wigner/) | [wigner](wigner/) |
| `Keldysh.wigner_trace` | [wigner](wigner/) | [wigner](wigner/) |
| `KramersKronigPlan.evaluate` | [batch](batch/) | [batch](batch/) |
| `MatrixSpectrum()` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.boson_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.continuum` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.element` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.imaginary_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.moment` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.moment_about` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.occupation` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatsubaraGF.dyson` | [sampled](sampled/) | [sampled](sampled/) |
| `MatsubaraGF.self_energy` | [sampled](sampled/) | [sampled](sampled/) |
| `MatsubaraGF.to_tau` | [sampled](sampled/) | [sampled](sampled/) |
| `PowerBand()` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.continuum` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.imaginary_time` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.moment` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.occupation` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `Quench.at` | [quench](quench/) | [quench](quench/) |
| `Quench.retarded` | [quench](quench/) | [quench](quench/) |
| `Quench.time_average` | [quench](quench/) | [quench](quench/) |
| `RealFrequencyGF.dyson` | [sampled](sampled/) | [sampled](sampled/) |
| `RealFrequencyGF.self_energy` | [sampled](sampled/) | [sampled](sampled/) |
| `RealFrequencyGF.spectral_density` | [sampled](sampled/) | [sampled](sampled/) |
| `RelativeTime.transform` | [wigner](wigner/) | [memory](memory/), [wigner](wigner/) |
| `RelativeTime.truncated` | [wigner](wigner/) | [wigner](wigner/) |
| `Spectrum()` | [batch](batch/), [density-iw](density-iw/), [hubbard-atom](hubbard-atom/), [hybridization](hybridization/), [quench](quench/), [resolution](resolution/), [retarded](retarded/), [thermal-edge](thermal-edge/), [weighted-band](weighted-band/) | [batch](batch/), [density-iw](density-iw/), [hubbard-atom](hubbard-atom/), [hybridization](hybridization/), [kramers-kronig](kramers-kronig/), [oscillator](oscillator/), [quench](quench/), [resolution](resolution/), [resonant-level](resonant-level/), [retarded](retarded/), [thermal-edge](thermal-edge/), [weighted-band](weighted-band/) |
| `Spectrum.boson_time` | [thermal-edge](thermal-edge/) | [oscillator](oscillator/), [thermal-edge](thermal-edge/) |
| `Spectrum.continuum` | [mixed-spectrum](mixed-spectrum/), [retarded](retarded/) | [mixed-spectrum](mixed-spectrum/) |
| `Spectrum.from_density` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.from_imaginary_part` | [kramers-kronig](kramers-kronig/) | [kramers-kronig](kramers-kronig/) |
| `Spectrum.from_poles` | [hybridization](hybridization/), [nrg-observables](nrg-observables/), [oscillator](oscillator/), [resonant-level](resonant-level/) | [hybridization](hybridization/), [nrg-observables](nrg-observables/), [oscillator](oscillator/), [resonant-level](resonant-level/) |
| `Spectrum.imaginary_time` | [density-tau](density-tau/), [hubbard-atom](hubbard-atom/), [moment-convergence](moment-convergence/) | [density-tau](density-tau/), [hubbard-atom](hubbard-atom/), [moment-convergence](moment-convergence/) |
| `Spectrum.moment` | [bethe-step](bethe-step/), [gapped-bands](gapped-bands/), [mixed-spectrum](mixed-spectrum/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/), [quench](quench/), [read-spectrum](read-spectrum/), [weighted-band](weighted-band/) | [bethe-step](bethe-step/), [broaden-lines](broaden-lines/), [gapped-bands](gapped-bands/), [mixed-spectrum](mixed-spectrum/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/), [quench](quench/), [read-spectrum](read-spectrum/), [sampled](sampled/), [weighted-band](weighted-band/) |
| `Spectrum.moment_about` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `Spectrum.occupation` | [density-tau](density-tau/), [mixed-spectrum](mixed-spectrum/), [nrg-observables](nrg-observables/), [read-spectrum](read-spectrum/) | [density-tau](density-tau/), [mixed-spectrum](mixed-spectrum/), [nrg-observables](nrg-observables/), [read-spectrum](read-spectrum/), [resonant-level](resonant-level/), [spectral-tail](spectral-tail/) |
| `Spectrum.tail` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.weighted` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.weighted_about` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `TransformPlan()` | [batch](batch/) | [batch](batch/) |
| `TransformPlan.evaluate` | [batch](batch/) | [batch](batch/) |
| `TransformPlan.evaluate_into` | [batch](batch/) | [batch](batch/) |
| `TwoTime()` | [memory](memory/) | [memory](memory/) |
| `TwoTime.transform` | [memory](memory/) | [memory](memory/) |
| `TwoTime.wigner_trace` | [memory](memory/) | [memory](memory/) |
