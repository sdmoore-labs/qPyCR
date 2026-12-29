"""
qPyCR: A Python package for analyzing real-time qPCR data.

The program accepts raw, unadjusted CSV (.csv), RDES (.tsv), and RDML (.rdml) inputs (not platform-corrected).
Default output is a single:
[Data_Name]--qPyCR_Analysis_Outputs--[Date/time].csv

Reports max/KD (performance), Cq, and Seed for each sample.
Columns: Sample, Target, Amplification_Status, Max_KD_Ratio, Cq, Seed.

See LICENSE and README for additional information.
"""

__author__ = "Sean D. Moore"
__copyright__ = "Copyright 2025"
__credits__ = ["Sean D. Moore"]
__license__ = "MIT"
__version__ = "1.5.0"
__maintainer__ = "Sean D. Moore"
__email__ = "sean.moore@ucf.edu"
__status__ = "Development"
