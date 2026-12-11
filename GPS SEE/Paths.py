# Folders used by every script of the GNSS SEE analysis. Change them here only.
# In June 2023 the scripts ran on a workstation with Triton mounted at
# /home/anton/Desktop/triton_work/, and these were
#   /home/anton/Desktop/triton_work/LET/Chess/
#   /home/anton/Desktop/triton_work/Chess1 GNSS SEE Analysis/

# GRAS LET simulations: LETDir/<spectrum>/<thickness>/Res/*.csv
LETDir = "/scratch/work/fetzera1/GRAS/1Tile/LET_Histograms/Chess1/"

# Plots and SEERates.csv are written here. The surviving results of 21 June 2023 are in
# /scratch/work/fetzera1/GRAS/OLD/Chess1 GNSS SEE Analysis/ and are not touched.
AnalysisDir = LETDir + "GNSS SEE Analysis/"
