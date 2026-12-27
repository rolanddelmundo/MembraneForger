# About

## Cite

If you use MembraneForger, cite this repository with
[CITATION.cff](https://github.com/rolanddelmundo/MembraneForger/blob/main/CITATION.cff), together with the tools it
builds on: Martini 3, mstool, CHARMM36, CHARMM-GUI, CGenFF, GROMACS, and PPM 3.0 or OPM when you use them for
orientation.

## Built on

| Tool | Used for |
|---|---|
| [Martini 3](https://cgmartini.nl/) | the coarse-grained plasma membranes |
| [mstool](https://github.com/ksy141/mstool) | backmapping the membrane to all atoms; S. Kim, J. Phys. Chem. B 127, 10488 (2023), [doi:10.1021/acs.jpcb.3c05593](https://doi.org/10.1021/acs.jpcb.3c05593) |
| [CHARMM36 and CHARMM-GUI](https://www.charmm-gui.org/) | the force field and the `--short` equilibration schedule |
| [CGenFF](https://cgenff.com/) | ligand parameters |
| [GROMACS](https://www.gromacs.org/) | topology checks, solvation and minimization |
| [OPM and PPM 3.0](https://opm.phar.umich.edu/) | membrane orientation |

## Author

Roland Del Mundo ([rdelmundo@coh.org](mailto:rdelmundo@coh.org)).

## License

MIT. Bundled force-field and mapping data keep their own terms. See
[LICENSE.txt](https://github.com/rolanddelmundo/MembraneForger/blob/main/LICENSE.txt).

## Contributing and support

- [Source on GitHub](https://github.com/rolanddelmundo/MembraneForger)
- [Report a problem](https://github.com/rolanddelmundo/MembraneForger/issues). Attach `run_manifest.json` and
  `membranebuilder.log`.
- [Changelog](https://github.com/rolanddelmundo/MembraneForger/blob/main/membraneforger/CHANGELOG.md)
- [Contributing](https://github.com/rolanddelmundo/MembraneForger/blob/main/CONTRIBUTING.md)
