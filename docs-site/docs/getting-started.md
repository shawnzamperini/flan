# Getting Started

!!! note "To be written"
    A tutorial: install Flan, run a first case and look at the results.

## Example: the ExB drift test

The test cases in `regression/` are complete input files. To run the ExB
drift test, which follows 100 particles through constant electric and
magnetic fields:

```bash
/path/to/flan/scripts/flan_setup.sh test_exb
cd test_exb
cp /path/to/flan/regression/test_exb.cpp .
make
./test_exb
```

The copy replaces the blank input file, since it has the same name. The
results are in `exb.nc`, named after its `case_name`.
