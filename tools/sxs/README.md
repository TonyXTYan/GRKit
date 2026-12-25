# SXS import

`sxs_import.py` downloads a few runs of the SXS catalogue from Zenodo, writes the small files in
`crates/grkit-methods/data/sxs/` and prints its checks (remnant against Husa et al. 2016, ringdown against the Kerr
quasi-normal mode, waveform energy and kick, the comparison resolution).

```sh
python3 -m venv .venv && .venv/bin/pip install sxs qnm h5py scipy
.venv/bin/python tools/sxs/sxs_import.py /tmp/sxs-cache crates/grkit-methods/data/sxs
```

`compare_phenom.py` holds the labs' merger signal against eleven more runs ([docs/labs.md](../../docs/labs.md)). It keeps their files in the folder that it is given, about 1 GB:

```sh
labs/tools/build_wasm.sh && .venv/bin/python tools/sxs/compare_phenom.py /tmp/sxs-more
```

The raw catalogue files (HDF5, a few MB each per resolution) go into the cache folder, not the repository. To add a
run, add its SXS id, Zenodo record, resolutions and modes to `RUNS`, and its id to `grkit_methods::sxs::RUNS`.
