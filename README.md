# PXRD Analysis Agent Skill

**Experimental.** An instruction-only [Agent Skill](https://agentskills.io/specification) for powder X-ray diffraction analysis. It helps an agent choose an existing tool, compare experimental and calculated patterns, index a candidate cell, screen phases, and decide when profile fitting or structural refinement is justified. It is not a standalone analysis program.

## Install and use

Copy or clone this repository into a folder named `pxrd-analysis-skill`. Add that folder to your client's skills directory or import it using your client's skill manager. Alternatively, provide [SKILL.md](SKILL.md) and its linked [execution reference](references/execution.md) to an agent with authorized access to the data and software.

Example request: “Use the PXRD Analysis Agent Skill on this powder pattern. Check the wavelength and explain which phase conclusions the evidence supports.”

## Tools and validation

Use only the tools needed for the chosen route: pymatgen for forward checks; GSAS-II or TREOR90 for indexing; Chekcell and PowderCell for optional Windows GUI checks; FullProf or GSAS-II for supported fitting routes. Install tools from their own distributions; none are bundled.

The recipes are based on specific local Windows runs, including indexing with a reference check, GPX setup and staged Le Bail fitting, and FullProf tests with compatible Le Bail and Rietveld input pairs. Unconstrained fits did not always converge. The redacted snippets were checked statically, not replayed in release preparation. No cross-platform, cross-version, or comparative agent benchmark is claimed. An indexed cell or lower residual alone does not identify a phase.

## License

[MIT](LICENSE) applies only to the original material in this repository. Third-party tools and data are not included and retain their own terms.
