"""Genome map of the phage cocktail.

Requirements:  pip install biopython reportlab
TIF/PNG output also needs a reportlab bitmap backend (e.g. pip install rlPyCairo).
"""
from pathlib import Path

from Bio import SeqIO
from Bio.Graphics import GenomeDiagram
from reportlab.lib import colors

# ---- Settings ---------------------------------------------------------------
ANNOTATION_DIR = Path.home() / "Erfan_projects/phage_therapy_J_Hadi/phage_genomes/annotations"

# Top-to-bottom order of the tracks in the figure
COCKTAIL_PHAGES = ["KPD", "USP1", "USP5", "USP2", "USP3", "HMGUsm2"]
OUTPUT_FILE = "phage_cocktail.TIF"

# Colours by gene function. Anything not listed here is drawn light grey.
BLUE, GREEN, RED, PURPLE, YELLOW = (
    colors.HexColor(c) for c in ("#5DADE2", "#58D68D", "#E74C3C", "#C39BD3", "#F1C40F")
)
FUNCTION_COLORS = {
    "connector": BLUE,
    "head and packaging": BLUE,
    "tail": BLUE,
    "DNA, RNA and nucleotide metabolism": GREEN,
    "lysis": RED,
    "moron, auxiliary metabolic gene and host takeover": PURPLE,
    "other": PURPLE,
    "transcription regulation": YELLOW,
    "tRNAs": YELLOW,
}
UNKNOWN_COLOR = colors.lightgrey
BORDER_WIDTH = 2
TAIL_BORDER_WIDTH = 1  # tail genes get a thinner border, as in the original


# ---- Helper functions -------------------------------------------------------
def gene_function(feature):
    """Return the 'function' qualifier as one string ('' if missing).

    Some files split "DNA, RNA and nucleotide metabolism" at the commas,
    so the parts are joined back together.
    """
    return ",".join(feature.qualifiers.get("function", []))


def draw_genome_map(records, title, outfile, fmt):
    """Draw one linear track per record, colouring each CDS by gene function."""
    diagram = GenomeDiagram.Diagram(title)

    for record in records:
        # Level 1 for every record, as in the original notebook
        track = diagram.new_track(1, name=record.name, start=0, end=len(record), height=0.3)
        feature_set = track.new_set()

        for feature in record.features:
            if feature.type != "CDS":
                continue

            function = gene_function(feature)
            color = FUNCTION_COLORS.get(function)

            if color is None:  # unknown function: grey, no border
                feature_set.add_feature(
                    feature, sigil="ARROW", arrowshaft_height=1.0, color=UNKNOWN_COLOR
                )
            else:
                feature_set.add_feature(
                    feature, sigil="ARROW", arrowshaft_height=1.0, color=color,
                    border=colors.black,
                    borderwidth=TAIL_BORDER_WIDTH if function == "tail" else BORDER_WIDTH,
                )

    diagram.draw(
        format="linear", orientation="landscape", pagesize="A1",
        fragments=1, start=0, end=max(len(r) for r in records),
    )
    diagram.write(outfile, fmt)


# ---- Run --------------------------------------------------------------------
if __name__ == "__main__":
    records = [SeqIO.read(ANNOTATION_DIR / f"{name}.gbk", "genbank") for name in COCKTAIL_PHAGES]
    draw_genome_map(records, "Phage Cocktail", OUTPUT_FILE, "TIF")
