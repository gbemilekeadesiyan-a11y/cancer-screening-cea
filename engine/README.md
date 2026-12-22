# Engine (owner: Samuel)

The model code. Reads every number from `inputs/inputs.csv` through `load_inputs.R`, runs the Markov cohort, and writes ICER tables and plots to `results/`.

- `load_inputs.R`: loads and checks the shared inputs file
- `model_crc.R`: moves people between states each year (22 states: the 7 health states, with each stage split by years since diagnosis)
- `calibrate_crc.R`: tunes cancer onset until diagnoses match SEER
- `cea_crc.R`: costs, QALYs, the ICER, break-even device price and scenarios. Writes to `results/`
- `sensitivity_crc.R`: changes one input at a time and records the break-even price (tornado data)
- `tutorial/`: the DARTH intro tutorial, reproduced as a warm-up
