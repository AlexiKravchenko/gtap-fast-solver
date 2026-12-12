# AGENTS.md — model/ (do not edit)

The files of this folder are the standard GTAP model, version 7, byte for byte as published and
compiled. Every prepared closure of every user is tied to them by SHA-256 (`model/README.md` lists the
hashes; `.gitattributes` keeps git from changing their line endings).

- Do not edit, reformat, re-save or re-encode `gtapv7.tab`, `gtapv7.sti`, `standard.cmf`,
  `gtapv7.axt` or `gtapv7.axs`, and do not add another compiled pair here.
- To change the model, copy `gtapv7.tab` and `gtapv7.sti` to a folder outside the repository and
  follow `model/README.md`, "A changed model" (and `docs/agents/RECIPES.md`, "A changed model").
- `README.md` here may be edited (documents only).
