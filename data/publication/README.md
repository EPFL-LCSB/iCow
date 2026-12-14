# iCow publication data

The [supplementary document](supplementaryFigures.docx) and [ten-page PDF proof](supplementaryFigures.pdf) contain four Extended Data figures, four supplementary atlas figures and a directory of nine workbooks. The [four-page journal supplement](Supplementary_Information.pdf) contains the four atlas pages and their legends. Keep the documents beside the `tables` and `sourceData` directories when downloading them together so the workbook links resolve.

| Directory | Contents |
| --- | --- |
| [tables](tables) | Supplementary Tables 1–9, with captions and a worksheet index |
| [sourceData](sourceData) | One workbook for each of the six main figures and each of the four Extended Data figures |
| [numerical](numerical) | Tab-separated plotting values, model memberships, task outcomes and reconstruction input records |

Supplementary Table 9 supplies the data for all four supplementary atlas figures. The [model catalog](../../models/manifest.tsv) lists the generic iCowV25 parent and 60 accepted CPLEX context models in MAT and SBML. Model paths inside Table 6 resolve from the repository root. Source descriptions in workbook index sheets identify public paths or original input filenames.

The [publication checksums](MANIFEST.sha256) cover this directory, the [figures](../../figures) and their [plotting code](../../plotting). Run `sha256sum -c data/publication/MANIFEST.sha256` at the repository root to verify them.
