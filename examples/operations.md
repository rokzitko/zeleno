# Operation index

The tables list the calculations that use each routine in C++ and Python.
Each link leads to the physical model, derivation and numerical results.
`Type()` denotes evaluation of a callable object. A dash indicates that no
direct call was identified in that language. The index includes calls used
for numerical checks but excludes constructors, accessors and individual options.

`tools/example_coverage.py` records Python calls during execution and identifies
explicit C++ calls on named, typed objects and optional TRIQS calls in the source.
`examples/check.py` compares the calculated observables with reference values.

## Functions

| Operation | C++ | Python |
|------------------------------------|---------------------------|---------------------------|
| `adaptive_broaden` | [nrg-adaptive](nrg-adaptive/) | [nrg-adaptive](nrg-adaptive/) |
| `adaptive_convolve` | [nrg-adaptive](nrg-adaptive/) | [nrg-adaptive](nrg-adaptive/) |
| `attainable_digits` | [dyson-grid](dyson-grid/) | [dyson-grid](dyson-grid/) |
| `audit_impurity` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
| `band_root` | [band-shapes](band-shapes/) | — |
| `bath_pole` | [bath-pole](bath-pole/), [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `bath_poles` | [gapped-bands](gapped-bands/), [pole-separation](pole-separation/) | [gapped-bands](gapped-bands/), [pole-separation](pole-separation/) |
| `bin_poles` | [resolution](resolution/) | [resolution](resolution/) |
| `bound_states` | [bound-level](bound-level/), [hard-gap](hard-gap/), [subgap-state](subgap-state/) | [bound-level](bound-level/), [hard-gap](hard-gap/), [subgap-state](subgap-state/) |
| `broaden` | [broaden-lines](broaden-lines/), [resolution](resolution/) | [broaden-lines](broaden-lines/), [resolution](resolution/) |
| `bubble` | [atomic-response](atomic-response/), [local-diagrams](local-diagrams/) | [atomic-response](atomic-response/), [local-diagrams](local-diagrams/) |
| `central_peak` | [resonant-level](resonant-level/) | [resonant-level](resonant-level/) |
| `chain` | [band-shapes](band-shapes/), [lattice-dos](lattice-dos/) | [band-shapes](band-shapes/), [lattice-dos](lattice-dos/) |
| `check_causality` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
| `check_friedel` | [resonant-level](resonant-level/) | [resonant-level](resonant-level/) |
| `check_joint` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
| `check_moments` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
| `check_samples` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
| `check_stieltjes` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
| `compare_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `completed_boson_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `completed_imaginary_time` | [spectral-tail](spectral-tail/) | [spectral-tail](spectral-tail/) |
| `completed_occupation` | [spectral-tail](spectral-tail/) | [spectral-tail](spectral-tail/) |
| `completed_transform` | [resolution](resolution/), [spectral-tail](spectral-tail/) | [resolution](resolution/), [spectral-tail](spectral-tail/) |
| `compress` | [controlled-bath](controlled-bath/) | [controlled-bath](controlled-bath/) |
| `contour_dyson` | [contour](contour/), [memory](memory/) | [contour](contour/), [memory](memory/) |
| `convolve` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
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
| `discretize` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `dyson` | [bethe-step](bethe-step/), [dyson-grid](dyson-grid/), [fluctuation](fluctuation/) | [bethe-step](bethe-step/), [dyson-grid](dyson-grid/), [fluctuation](fluctuation/) |
| `embedded_zeros` | [soft-zero](soft-zero/) | [soft-zero](soft-zero/) |
| `fermi` | [contour](contour/), [fluctuation](fluctuation/), [matrix-lehmann](matrix-lehmann/) | [contour](contour/), [fluctuation](fluctuation/), [matrix-lehmann](matrix-lehmann/) |
| `fermion_boson` | [local-diagrams](local-diagrams/) | [local-diagrams](local-diagrams/) |
| `fit_spectral_weights` | [spectral-fit](spectral-fit/) | [spectral-fit](spectral-fit/) |
| `fit_tail` | [matrix-dyson](matrix-dyson/) | [matrix-dyson](matrix-dyson/) |
| `format_report` | — | [dyson-grid](dyson-grid/), [low-energy](low-energy/) |
| `fourier` | [memory](memory/) | [memory](memory/) |
| `from_triqs` | — | [triqs](triqs/) |
| `gauss_quadrature` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `gf_distance` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `hilbert` | [band-shapes](band-shapes/) | [band-shapes](band-shapes/) |
| `hybridization` | [bethe-step](bethe-step/), [falicov-kimball](falicov-kimball/), [hybridization](hybridization/), [square-bath](square-bath/) | [bethe-step](bethe-step/), [falicov-kimball](falicov-kimball/), [hybridization](hybridization/), [square-bath](square-bath/) |
| `improved_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `iw_to_tau` | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/) | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/) |
| `iw_to_tau_moments` | [moment-convergence](moment-convergence/), [oscillator](oscillator/) | [moment-convergence](moment-convergence/), [oscillator](oscillator/) |
| `jackknife` | [bath-pole](bath-pole/), [fit-errors](fit-errors/), [jackknife](jackknife/) | [jackknife](jackknife/) |
| `jackknife_bath_pole` | — | [bath-pole](bath-pole/) |
| `jackknife_mean` | — | [fit-errors](fit-errors/), [gap-test](gap-test/) |
| `kramers_kronig` | [kk-grid](kk-grid/), [kramers-kronig](kramers-kronig/) | [kk-grid](kk-grid/), [kramers-kronig](kramers-kronig/) |
| `langreth` | [memory](memory/) | [memory](memory/) |
| `lattice_hybridization` | [bethe-step](bethe-step/), [hybridization](hybridization/), [lattice-dmft](lattice-dmft/) | [bethe-step](bethe-step/), [hybridization](hybridization/), [lattice-dmft](lattice-dmft/) |
| `lehmann` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
| `logarithmic_grid` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `low_energy` | [fit-errors](fit-errors/), [low-energy](low-energy/) | [fit-errors](fit-errors/) |
| `low_energy_secant` | [low-energy](low-energy/) | [low-energy](low-energy/) |
| `matrix_bath_poles` | [matrix-coincidence](matrix-coincidence/), [matrix-poles](matrix-poles/) | [matrix-coincidence](matrix-coincidence/), [matrix-poles](matrix-poles/) |
| `matrix_bound_states` | [matrix-andreev](matrix-andreev/) | [matrix-andreev](matrix-andreev/) |
| `matrix_check_causality` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_check_joint` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_check_moments` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_check_samples` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_check_symmetry` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_completed_boson_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_completed_imaginary_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_completed_occupation` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_completed_transform` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `matrix_discretize` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_dyson` | [matrix-dyson](matrix-dyson/), [matrix-orbitals](matrix-orbitals/) | [matrix-dyson](matrix-dyson/), [matrix-orbitals](matrix-orbitals/) |
| `matrix_fermion_boson` | [matrix-vertex](matrix-vertex/) | [matrix-vertex](matrix-vertex/) |
| `matrix_hybridization` | [matrix-bath](matrix-bath/) | [matrix-bath](matrix-bath/) |
| `matrix_improved_self_energy` | [matrix-dyson](matrix-dyson/) | [matrix-dyson](matrix-dyson/) |
| `matrix_lattice_hybridization` | [matrix-bath](matrix-bath/) | [matrix-bath](matrix-bath/) |
| `matrix_lehmann` | [matrix-lehmann](matrix-lehmann/) | [matrix-lehmann](matrix-lehmann/) |
| `matrix_particle_hole` | [matrix-vertex](matrix-vertex/) | [matrix-vertex](matrix-vertex/) |
| `matrix_particle_pair` | [matrix-vertex](matrix-vertex/) | [matrix-vertex](matrix-vertex/) |
| `matrix_second_order` | [matrix-vertex](matrix-vertex/) | [matrix-vertex](matrix-vertex/) |
| `matrix_self_energy` | [matrix-dyson](matrix-dyson/) | [matrix-dyson](matrix-dyson/) |
| `matrix_star` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matrix_to_chain` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `matsubara` | [moment-convergence](moment-convergence/) | [moment-convergence](moment-convergence/) |
| `matsubara_grid` | [bethe-step](bethe-step/), [density-iw](density-iw/), [hubbard-atom](hubbard-atom/), [lattice-dmft](lattice-dmft/), [oscillator](oscillator/), [sampled](sampled/), [spectral-bounds](spectral-bounds/) | [bethe-step](bethe-step/), [density-iw](density-iw/), [hubbard-atom](hubbard-atom/), [lattice-dmft](lattice-dmft/), [oscillator](oscillator/), [sampled](sampled/), [spectral-bounds](spectral-bounds/) |
| `matsubara_sum` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
| `matsubara_sum_product` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
| `matsubara_values` | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/) | [hubbard-atom](hubbard-atom/), [iw-roundtrip](iw-roundtrip/) |
| `moment_distance` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `nambu_rotate` | [matrix-nambu](matrix-nambu/) | [matrix-nambu](matrix-nambu/) |
| `negative_weight` | [gap-test](gap-test/) | [gap-test](gap-test/) |
| `nrg_broaden` | [nrg-crossover](nrg-crossover/), [nrg-observables](nrg-observables/) | [nrg-crossover](nrg-crossover/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/) |
| `nrg_broaden_file` | [nrg-files](nrg-files/) | [nrg-files](nrg-files/) |
| `nrg_convolve` | [thermal-mesh](thermal-mesh/) | [thermal-mesh](thermal-mesh/) |
| `occupation_bounds` | [spectral-bounds](spectral-bounds/) | [spectral-bounds](spectral-bounds/) |
| `particle_hole` | [local-diagrams](local-diagrams/) | [local-diagrams](local-diagrams/) |
| `particle_pair` | [local-diagrams](local-diagrams/) | [local-diagrams](local-diagrams/) |
| `pick_disk` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
| `pick_witness` | [causal-samples](causal-samples/) | [causal-samples](causal-samples/) |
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
| `read_spectrum` | [hard-gap](hard-gap/) | [hard-gap](hard-gap/) |
| `read_table` | [atomic-response](atomic-response/), [band-shapes](band-shapes/), [batch](batch/), [bath-chain](bath-chain/), [bath-pole](bath-pole/), [bcc-peak](bcc-peak/), [bcs-chain](bcs-chain/), [bethe-step](bethe-step/), [bound-level](bound-level/), [broaden-lines](broaden-lines/), [causal-samples](causal-samples/), [contour](contour/), [controlled-bath](controlled-bath/), [density-iw](density-iw/), [density-tau](density-tau/), [dyson-grid](dyson-grid/), [estimator-comparison](estimator-comparison/), [falicov-kimball](falicov-kimball/), [fit-errors](fit-errors/), [fluctuation](fluctuation/), [gap-closing](gap-closing/), [gap-test](gap-test/), [gapped-bands](gapped-bands/), [gf-algebra](gf-algebra/), [hard-gap](hard-gap/), [heterostructure](heterostructure/), [hubbard-atom](hubbard-atom/), [hybridization](hybridization/), [impurity-band](impurity-band/), [ionic-chain](ionic-chain/), [iw-roundtrip](iw-roundtrip/), [jackknife](jackknife/), [kk-grid](kk-grid/), [kramers-kronig](kramers-kronig/), [lattice-dmft](lattice-dmft/), [lattice-dos](lattice-dos/), [lieb-flat](lieb-flat/), [local-diagrams](local-diagrams/), [low-energy](low-energy/), [matrix](matrix/), [matrix-andreev](matrix-andreev/), [matrix-bath](matrix-bath/), [matrix-block-chain](matrix-block-chain/), [matrix-coincidence](matrix-coincidence/), [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/), [matrix-dyson](matrix-dyson/), [matrix-lehmann](matrix-lehmann/), [matrix-nambu](matrix-nambu/), [matrix-orbitals](matrix-orbitals/), [matrix-poles](matrix-poles/), [matrix-subgap](matrix-subgap/), [matrix-thermal](matrix-thermal/), [matrix-vertex](matrix-vertex/), [measured-sigma](measured-sigma/), [memory](memory/), [mixed-spectrum](mixed-spectrum/), [moment-convergence](moment-convergence/), [nrg-adaptive](nrg-adaptive/), [nrg-crossover](nrg-crossover/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/), [oscillator](oscillator/), [pole-separation](pole-separation/), [power-law](power-law/), [quench](quench/), [read-spectrum](read-spectrum/), [reconstruction](reconstruction/), [resolution](resolution/), [resonant-level](resonant-level/), [retarded](retarded/), [shiba](shiba/), [soft-zero](soft-zero/), [spectral-bounds](spectral-bounds/), [spectral-fit](spectral-fit/), [spectral-tail](spectral-tail/), [square-bath](square-bath/), [square-saddle](square-saddle/), [subgap-state](subgap-state/), [thermal-edge](thermal-edge/), [thermal-mesh](thermal-mesh/), [weighted-band](weighted-band/), [wigner](wigner/) | — |
| `read_tdnrg` | — | [quench](quench/) |
| `reconstruct_matrix_spectrum` | [matrix-nambu](matrix-nambu/) | [matrix-nambu](matrix-nambu/) |
| `reconstruct_spectrum` | [reconstruction](reconstruction/) | [reconstruction](reconstruction/) |
| `report_dict` | — | [mixed-spectrum](mixed-spectrum/) |
| `resolution_scan` | — | [resolution](resolution/) |
| `scan_low_energy` | [low-energy](low-energy/), [measured-sigma](measured-sigma/) | [low-energy](low-energy/), [measured-sigma](measured-sigma/) |
| `scan_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `second_order` | [local-diagrams](local-diagrams/) | [local-diagrams](local-diagrams/) |
| `self_energy` | [dyson-grid](dyson-grid/), [fit-errors](fit-errors/), [fluctuation](fluctuation/) | [dyson-grid](dyson-grid/), [fluctuation](fluctuation/) |
| `semicircle` | [band-shapes](band-shapes/), [bethe-step](bethe-step/) | [band-shapes](band-shapes/), [bethe-step](bethe-step/) |
| `separate_bath_poles` | [pole-separation](pole-separation/) | [pole-separation](pole-separation/) |
| `separate_matrix_bath_poles` | [matrix-poles](matrix-poles/) | [matrix-poles](matrix-poles/) |
| `spectral_bounds` | [spectral-bounds](spectral-bounds/) | [spectral-bounds](spectral-bounds/) |
| `spectral_distance` | [gap-test](gap-test/) | [gap-test](gap-test/) |
| `spectral_self_energy` | [estimator-comparison](estimator-comparison/) | [estimator-comparison](estimator-comparison/) |
| `suppression` | [gap-test](gap-test/) | [gap-test](gap-test/) |
| `tau_to_iw` | [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/), [oscillator](oscillator/) | [iw-roundtrip](iw-roundtrip/), [moment-convergence](moment-convergence/), [oscillator](oscillator/) |
| `thermal_convolve` | [thermal-mesh](thermal-mesh/) | [thermal-mesh](thermal-mesh/) |
| `to_chain` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `to_triqs` | — | [triqs](triqs/) |
| `truncate_memory` | [memory](memory/) | [memory](memory/) |
| `volterra` | [memory](memory/) | [memory](memory/) |
| `wasserstein_distance` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `write_archive` | — | [triqs](triqs/) |
| `write_gf` | [sampled](sampled/) | [sampled](sampled/) |
| `write_spectrum` | [hard-gap](hard-gap/) | [hard-gap](hard-gap/) |
| `z_average` | [nrg-crossover](nrg-crossover/), [nrg-observables](nrg-observables/) | [nrg-crossover](nrg-crossover/), [nrg-observables](nrg-observables/) |

## Methods

| Operation | C++ | Python |
|------------------------------------|---------------------------|---------------------------|
| `AdaptiveRun.validate` | [nrg-files](nrg-files/) | [nrg-adaptive](nrg-adaptive/) |
| `BlockChain()` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `BlockChain.spectrum` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `BlockChain.truncated` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `Conventions.require_compatible` | [hard-gap](hard-gap/), [sampled](sampled/) | [sampled](sampled/) |
| `GF()` | [bethe-step](bethe-step/), [falicov-kimball](falicov-kimball/), [gf-algebra](gf-algebra/), [lattice-dmft](lattice-dmft/) | [bethe-step](bethe-step/), [falicov-kimball](falicov-kimball/), [gf-algebra](gf-algebra/), [lattice-dmft](lattice-dmft/), [matrix-downfold](matrix-downfold/), [soft-zero](soft-zero/) |
| `GF.adjoint` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `GF.decompose` | [gapped-bands](gapped-bands/), [gf-algebra](gf-algebra/), [hubbard-atom](hubbard-atom/) | [gapped-bands](gapped-bands/), [gf-algebra](gf-algebra/), [hubbard-atom](hubbard-atom/) |
| `GF.decompose_adaptive` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/), [soft-zero](soft-zero/) |
| `GF.derivative` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `GF.divided_difference` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `GF.frequency` | [atomic-response](atomic-response/), [bethe-step](bethe-step/), [gapped-bands](gapped-bands/), [gf-algebra](gf-algebra/), [hubbard-atom](hubbard-atom/), [lattice-dmft](lattice-dmft/), [matrix-downfold](matrix-downfold/), [soft-zero](soft-zero/) | [atomic-response](atomic-response/), [bethe-step](bethe-step/), [gapped-bands](gapped-bands/), [gf-algebra](gf-algebra/), [hubbard-atom](hubbard-atom/), [lattice-dmft](lattice-dmft/), [matrix-downfold](matrix-downfold/), [soft-zero](soft-zero/) |
| `GF.high_frequency` | [gf-algebra](gf-algebra/) | [gf-algebra](gf-algebra/), [soft-zero](soft-zero/) |
| `GF.inverse` | [gf-algebra](gf-algebra/), [hubbard-atom](hubbard-atom/), [lattice-dmft](lattice-dmft/) | [bethe-step](bethe-step/), [gapped-bands](gapped-bands/), [gf-algebra](gf-algebra/), [hubbard-atom](hubbard-atom/), [lattice-dmft](lattice-dmft/), [matrix-downfold](matrix-downfold/), [soft-zero](soft-zero/) |
| `GF.reflected` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `GF.to_iw` | [gf-algebra](gf-algebra/) | [gf-algebra](gf-algebra/) |
| `GF.to_real` | [gf-algebra](gf-algebra/) | [gf-algebra](gf-algebra/) |
| `ImaginaryTimeGF.to_iw` | [sampled](sampled/) | [sampled](sampled/) |
| `Jackknife.covariance` | — | [bath-pole](bath-pole/), [fit-errors](fit-errors/) |
| `JacobiChain()` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `JacobiChain.spectrum` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `JacobiChain.truncated` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `Keldysh()` | [memory](memory/) | [contour](contour/), [memory](memory/) |
| `Keldysh.occupation` | [wigner](wigner/) | [wigner](wigner/) |
| `Keldysh.wigner_trace` | [wigner](wigner/) | [wigner](wigner/) |
| `KramersKronigPlan.evaluate` | [batch](batch/) | [batch](batch/) |
| `MatrixGF()` | [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/) | [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/) |
| `MatrixGF.adjoint` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixGF.decompose` | [matrix-dmft](matrix-dmft/) | [matrix-dmft](matrix-dmft/) |
| `MatrixGF.decompose_adaptive` | [matrix-lehmann](matrix-lehmann/) | [matrix-lehmann](matrix-lehmann/) |
| `MatrixGF.derivative` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixGF.divided_difference` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixGF.frequency` | [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/) | [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/) |
| `MatrixGF.high_frequency` | [matrix-dmft](matrix-dmft/) | [matrix-dmft](matrix-dmft/) |
| `MatrixGF.inverse` | [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/) | [matrix-dmft](matrix-dmft/), [matrix-downfold](matrix-downfold/), [matrix-lehmann](matrix-lehmann/) |
| `MatrixGF.project` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixGF.reflected` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixGF.schur_complement` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixGF.transpose` | [matrix-downfold](matrix-downfold/) | [matrix-downfold](matrix-downfold/) |
| `MatrixSpectrum()` | [matrix-thermal](matrix-thermal/) | [matrix-block-chain](matrix-block-chain/), [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.boson_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.broadened` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.continuum` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.continuum_gaps` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.continuum_support` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.continuum_weight` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.element` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.from_bands` | [matrix-andreev](matrix-andreev/), [matrix-subgap](matrix-subgap/) | [matrix-andreev](matrix-andreev/), [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.gaps` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.imaginary_time` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.integrate` | [matrix-lehmann](matrix-lehmann/) | [matrix-lehmann](matrix-lehmann/) |
| `MatrixSpectrum.merge_poles` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.moment` | [matrix-block-chain](matrix-block-chain/), [matrix-lehmann](matrix-lehmann/), [matrix-subgap](matrix-subgap/), [matrix-thermal](matrix-thermal/) | [matrix-block-chain](matrix-block-chain/), [matrix-lehmann](matrix-lehmann/), [matrix-subgap](matrix-subgap/), [matrix-thermal](matrix-thermal/), [matrix-vertex](matrix-vertex/) |
| `MatrixSpectrum.moment_about` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.nambu_rotated` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.occupation` | [matrix-thermal](matrix-thermal/) | [matrix-thermal](matrix-thermal/) |
| `MatrixSpectrum.only_poles` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.particle_hole` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.pole_weight` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.poles_in` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.reflected` | [matrix-andreev](matrix-andreev/) | [matrix-andreev](matrix-andreev/) |
| `MatrixSpectrum.restrict` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.shifted` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.support` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.weight` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixSpectrum.without_poles` | [matrix-subgap](matrix-subgap/) | [matrix-subgap](matrix-subgap/) |
| `MatrixStar()` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `MatrixStar.spectrum` | [matrix-block-chain](matrix-block-chain/) | [matrix-block-chain](matrix-block-chain/) |
| `MatsubaraGF.dyson` | [sampled](sampled/) | [sampled](sampled/) |
| `MatsubaraGF.inverse` | [sampled](sampled/) | [sampled](sampled/) |
| `MatsubaraGF.self_energy` | [sampled](sampled/) | [sampled](sampled/) |
| `MatsubaraGF.to_tau` | [sampled](sampled/) | [sampled](sampled/) |
| `PowerBand()` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.as_band` | [heterostructure](heterostructure/) | [heterostructure](heterostructure/) |
| `PowerBand.continuum` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.imaginary_time` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.moment` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `PowerBand.occupation` | [thermal-edge](thermal-edge/) | [thermal-edge](thermal-edge/) |
| `Quench.at` | [quench](quench/) | [quench](quench/) |
| `Quench.retarded` | [quench](quench/) | [quench](quench/) |
| `Quench.time_average` | [quench](quench/) | [quench](quench/) |
| `RealFrequencyGF.dyson` | [sampled](sampled/) | [sampled](sampled/) |
| `RealFrequencyGF.inverse` | [sampled](sampled/) | [sampled](sampled/) |
| `RealFrequencyGF.self_energy` | [sampled](sampled/) | [sampled](sampled/) |
| `RealFrequencyGF.spectral_density` | [sampled](sampled/) | [sampled](sampled/) |
| `RelativeTime.transform` | [wigner](wigner/) | [memory](memory/), [wigner](wigner/) |
| `RelativeTime.truncated` | [wigner](wigner/) | [wigner](wigner/) |
| `Spectrum()` | [batch](batch/), [bath-chain](bath-chain/), [density-iw](density-iw/), [hard-gap](hard-gap/), [hubbard-atom](hubbard-atom/), [hybridization](hybridization/), [ionic-chain](ionic-chain/), [lattice-dos](lattice-dos/), [lieb-flat](lieb-flat/), [power-law](power-law/), [quench](quench/), [resolution](resolution/), [retarded](retarded/), [square-bath](square-bath/), [thermal-edge](thermal-edge/), [weighted-band](weighted-band/) | [batch](batch/), [bath-chain](bath-chain/), [bcs-chain](bcs-chain/), [controlled-bath](controlled-bath/), [density-iw](density-iw/), [hard-gap](hard-gap/), [hubbard-atom](hubbard-atom/), [hybridization](hybridization/), [impurity-band](impurity-band/), [ionic-chain](ionic-chain/), [kramers-kronig](kramers-kronig/), [lattice-dos](lattice-dos/), [lieb-flat](lieb-flat/), [oscillator](oscillator/), [power-law](power-law/), [quench](quench/), [resolution](resolution/), [resonant-level](resonant-level/), [retarded](retarded/), [spectral-bounds](spectral-bounds/), [square-bath](square-bath/), [thermal-edge](thermal-edge/), [weighted-band](weighted-band/) |
| `Spectrum.boson_time` | [thermal-edge](thermal-edge/) | [oscillator](oscillator/), [thermal-edge](thermal-edge/) |
| `Spectrum.broadened` | [heterostructure](heterostructure/), [power-law](power-law/) | [heterostructure](heterostructure/), [power-law](power-law/) |
| `Spectrum.compress_poles` | [bath-chain](bath-chain/) | [bath-chain](bath-chain/) |
| `Spectrum.continuum` | [bcc-peak](bcc-peak/), [gap-closing](gap-closing/), [heterostructure](heterostructure/), [mixed-spectrum](mixed-spectrum/), [retarded](retarded/), [shiba](shiba/), [square-bath](square-bath/) | [bcc-peak](bcc-peak/), [gap-closing](gap-closing/), [heterostructure](heterostructure/), [mixed-spectrum](mixed-spectrum/), [shiba](shiba/), [square-bath](square-bath/) |
| `Spectrum.continuum_gaps` | [subgap-state](subgap-state/) | [subgap-state](subgap-state/) |
| `Spectrum.continuum_support` | [hard-gap](hard-gap/), [heterostructure](heterostructure/) | [hard-gap](hard-gap/), [heterostructure](heterostructure/) |
| `Spectrum.continuum_weight` | [bound-level](bound-level/), [impurity-band](impurity-band/) | [bound-level](bound-level/), [impurity-band](impurity-band/) |
| `Spectrum.from_bands` | [bcc-peak](bcc-peak/), [bcs-chain](bcs-chain/), [bethe-step](bethe-step/), [bound-level](bound-level/), [falicov-kimball](falicov-kimball/), [hard-gap](hard-gap/), [heterostructure](heterostructure/), [ionic-chain](ionic-chain/), [lattice-dmft](lattice-dmft/), [lieb-flat](lieb-flat/), [power-law](power-law/), [shiba](shiba/), [soft-zero](soft-zero/), [square-bath](square-bath/), [square-saddle](square-saddle/), [subgap-state](subgap-state/) | [bcc-peak](bcc-peak/), [bcs-chain](bcs-chain/), [bethe-step](bethe-step/), [bound-level](bound-level/), [falicov-kimball](falicov-kimball/), [hard-gap](hard-gap/), [heterostructure](heterostructure/), [ionic-chain](ionic-chain/), [lattice-dmft](lattice-dmft/), [lieb-flat](lieb-flat/), [power-law](power-law/), [shiba](shiba/), [soft-zero](soft-zero/), [square-bath](square-bath/), [square-saddle](square-saddle/), [subgap-state](subgap-state/) |
| `Spectrum.from_density` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.from_imaginary_part` | [kramers-kronig](kramers-kronig/) | [kramers-kronig](kramers-kronig/) |
| `Spectrum.from_poles` | [bound-level](bound-level/), [causal-samples](causal-samples/), [heterostructure](heterostructure/), [hybridization](hybridization/), [lattice-dos](lattice-dos/), [lieb-flat](lieb-flat/), [local-diagrams](local-diagrams/), [nrg-observables](nrg-observables/), [oscillator](oscillator/), [resonant-level](resonant-level/), [shiba](shiba/), [spectral-bounds](spectral-bounds/), [subgap-state](subgap-state/) | [bound-level](bound-level/), [causal-samples](causal-samples/), [hybridization](hybridization/), [lattice-dos](lattice-dos/), [lieb-flat](lieb-flat/), [local-diagrams](local-diagrams/), [nrg-observables](nrg-observables/), [oscillator](oscillator/), [resonant-level](resonant-level/), [spectral-bounds](spectral-bounds/), [subgap-state](subgap-state/) |
| `Spectrum.gaps` | [gap-closing](gap-closing/), [hard-gap](hard-gap/), [ionic-chain](ionic-chain/) | [gap-closing](gap-closing/), [hard-gap](hard-gap/), [ionic-chain](ionic-chain/) |
| `Spectrum.imaginary_time` | [density-tau](density-tau/), [hubbard-atom](hubbard-atom/), [lieb-flat](lieb-flat/), [moment-convergence](moment-convergence/) | [density-tau](density-tau/), [hubbard-atom](hubbard-atom/), [lieb-flat](lieb-flat/), [moment-convergence](moment-convergence/) |
| `Spectrum.integrate` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `Spectrum.merge_poles` | [heterostructure](heterostructure/) | [heterostructure](heterostructure/), [shiba](shiba/) |
| `Spectrum.moment` | [bethe-step](bethe-step/), [bound-level](bound-level/), [gapped-bands](gapped-bands/), [hard-gap](hard-gap/), [ionic-chain](ionic-chain/), [lieb-flat](lieb-flat/), [mixed-spectrum](mixed-spectrum/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/), [quench](quench/), [read-spectrum](read-spectrum/), [square-bath](square-bath/), [square-saddle](square-saddle/), [subgap-state](subgap-state/), [weighted-band](weighted-band/) | [bcs-chain](bcs-chain/), [bethe-step](bethe-step/), [bound-level](bound-level/), [broaden-lines](broaden-lines/), [causal-samples](causal-samples/), [gapped-bands](gapped-bands/), [hard-gap](hard-gap/), [impurity-band](impurity-band/), [ionic-chain](ionic-chain/), [lattice-dmft](lattice-dmft/), [lieb-flat](lieb-flat/), [local-diagrams](local-diagrams/), [mixed-spectrum](mixed-spectrum/), [nrg-files](nrg-files/), [nrg-observables](nrg-observables/), [quench](quench/), [read-spectrum](read-spectrum/), [sampled](sampled/), [soft-zero](soft-zero/), [square-bath](square-bath/), [square-saddle](square-saddle/), [subgap-state](subgap-state/), [weighted-band](weighted-band/) |
| `Spectrum.moment_about` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `Spectrum.occupation` | [density-tau](density-tau/), [hard-gap](hard-gap/), [ionic-chain](ionic-chain/), [mixed-spectrum](mixed-spectrum/), [nrg-observables](nrg-observables/), [read-spectrum](read-spectrum/) | [atomic-response](atomic-response/), [controlled-bath](controlled-bath/), [density-tau](density-tau/), [hard-gap](hard-gap/), [ionic-chain](ionic-chain/), [mixed-spectrum](mixed-spectrum/), [nrg-observables](nrg-observables/), [read-spectrum](read-spectrum/), [resonant-level](resonant-level/), [spectral-bounds](spectral-bounds/), [spectral-tail](spectral-tail/) |
| `Spectrum.only_poles` | [heterostructure](heterostructure/) | [heterostructure](heterostructure/) |
| `Spectrum.pole_weight` | [shiba](shiba/), [subgap-state](subgap-state/) | [atomic-response](atomic-response/), [shiba](shiba/), [soft-zero](soft-zero/), [subgap-state](subgap-state/) |
| `Spectrum.poles_in` | [subgap-state](subgap-state/) | [subgap-state](subgap-state/) |
| `Spectrum.refine` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `Spectrum.reflected` | [bcs-chain](bcs-chain/), [gap-closing](gap-closing/), [heterostructure](heterostructure/), [impurity-band](impurity-band/), [power-law](power-law/), [shiba](shiba/), [spectral-bounds](spectral-bounds/), [subgap-state](subgap-state/) | [atomic-response](atomic-response/), [bcc-peak](bcc-peak/), [bcs-chain](bcs-chain/), [bound-level](bound-level/), [gap-closing](gap-closing/), [heterostructure](heterostructure/), [impurity-band](impurity-band/), [ionic-chain](ionic-chain/), [lieb-flat](lieb-flat/), [power-law](power-law/), [shiba](shiba/), [soft-zero](soft-zero/), [spectral-bounds](spectral-bounds/), [square-bath](square-bath/), [subgap-state](subgap-state/) |
| `Spectrum.regrid` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `Spectrum.restrict` | [impurity-band](impurity-band/) | [bcc-peak](bcc-peak/), [impurity-band](impurity-band/) |
| `Spectrum.reweight` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
| `Spectrum.shifted` | [heterostructure](heterostructure/) | [heterostructure](heterostructure/) |
| `Spectrum.simplify` | [gapped-bands](gapped-bands/) | [gapped-bands](gapped-bands/) |
| `Spectrum.support` | [gap-closing](gap-closing/), [hard-gap](hard-gap/) | [gap-closing](gap-closing/), [hard-gap](hard-gap/) |
| `Spectrum.tail` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.thermal_split` | [atomic-response](atomic-response/) | [atomic-response](atomic-response/) |
| `Spectrum.weight` | [bcc-peak](bcc-peak/), [gap-closing](gap-closing/), [power-law](power-law/) | [bcc-peak](bcc-peak/), [gap-closing](gap-closing/), [power-law](power-law/) |
| `Spectrum.weighted` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.weighted_about` | [weighted-band](weighted-band/) | [weighted-band](weighted-band/) |
| `Spectrum.without_poles` | [lieb-flat](lieb-flat/), [subgap-state](subgap-state/) | [lieb-flat](lieb-flat/), [subgap-state](subgap-state/) |
| `TransformPlan()` | [batch](batch/) | [batch](batch/) |
| `TransformPlan.evaluate` | [batch](batch/) | [batch](batch/) |
| `TransformPlan.evaluate_into` | [batch](batch/) | [batch](batch/) |
| `TwoTime()` | [memory](memory/) | [memory](memory/) |
| `TwoTime.transform` | [memory](memory/) | [memory](memory/) |
| `TwoTime.wigner_trace` | [memory](memory/) | [memory](memory/) |
