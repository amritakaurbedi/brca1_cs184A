"""Read the Findlay supplement, keep missense SNVs, validate coordinates
Writes data/interim/findlay.csv with one row per distinct DNA variant
"""

import pandas as pd
from config import FINDLAY_XLSX, INTERIM, GENOME_FASTA, BRCA1_CHROM

SHEET = 0

# left: name used everywhere downstream, right: header in the spreadsheet
