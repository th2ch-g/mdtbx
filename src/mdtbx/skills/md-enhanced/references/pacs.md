# PaCS-MD

[PaCS-Toolkit](https://github.com/Kitaolab/PaCS-Toolkit) runs the cycles: many
short MD runs start from the structures furthest along a coordinate.

- Follow several independent trials. Within one, all replicas share ancestors.
- `mdtbx pacs_trjcat -t trialN/trial001 -r REFERENCE.tpr --index index.ndx -k GROUP`
  joins the cycles of a trial and makes the coordinates continuous.
- Each replica of each cycle is a separate short trajectory. For `md-msm` keep
  them separate: an array of shape (trajectories, frames, features), never one
  concatenated series, or false transitions appear between the ends.
- PaCS-Toolkit repeats the starting frame at the head of a trial. Compare
  `frames − 1` with cycles × replicas × frames per run before reshaping.
- The distribution along the path is not an equilibrium one. Use the Markov
  model for free energies and rates.
