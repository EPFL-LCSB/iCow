# iCow figures

The six [main figures](main) each have a PDF and a manuscript legend. Figure 1 is the author-drawn workflow, available as a [PDF](main/Figure1.pdf) and an [editable SVG](main/Figure1.svg). Figures 2–6 include the authors’ final artwork edits.

| Figure | Content |
| --- | --- |
| 1 | Reconstruction and tissue contextualization workflow |
| 2 | Reconstruction history, metabolic families and the iCow.ch comparison |
| 3 | Task assessment, MEMOTE and gene–reaction associations |
| 4 | Reduced bovine and human networks |
| 5 | Reaction, metabolite and gene retention in the 60 accepted contexts |
| 6 | Shared gene content and tissue-associated pathway retention |

The four [Extended Data figures](extended_data) describe reconstruction curation, atlas library coverage and assigned tissue tasks. The four [Supplementary Figures](supplementary) display the 185-subsystem atlas. Each is available as PDF and editable SVG, with its legend.

## Regenerate the plotted panels

From the repository root, install the [Python requirements](../plotting/requirements.txt) in a virtual environment and select a plot. The output directory receives the regenerated artwork. For example, this renders Extended Data Fig. 3 from the released library counts and context records.

```sh
python3 -m pip install -r plotting/requirements.txt
python3 plotting/reproduce.py ED3 --output /tmp/icow-ed3-check
```

The script accepts `Figure2` through `Figure6`, `ED1` through `ED4`, `SF1-4`, and `all`. Main-figure scripts rebuild the computational panels that preceded the authors’ final artwork edits. Figure 4 produces an editable Escher SVG. The other scripts produce SVG, PDF and PNG. Arial is used where available, with a sans-serif fallback.

For the supplementary atlas, every run derives all 11,100 reaction-retention observations from saved model memberships. It verifies the published clustering against the distances between active clusters before applying the leaf order used for Supplementary Table 9.
