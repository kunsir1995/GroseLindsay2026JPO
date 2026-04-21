# DSC From EM-APEX

This repository contains a MATLAB workflow for calculating diapycnal spiciness curvature (DSC) from an EM-APEX float NetCDF file.

## Files

- `DSC_From_EmApex_zk.m` - simplified MATLAB script for reading `em_apex_9971.nc`, calculating SA/CT/sigma0/spiciness, remapping to a density grid, calculating DSC, and plotting a red-blue spiciness-curvature section with color limits `[-150, 150]`.
- `em_apex_9971.nc` - EM-APEX input data used by the script.

## Notes

The local folder `Interleaving_paper-main/` is not included in this repository. It is the paper-author code from https://github.com/lindsayjgrose/Interleaving_paper and was used only as a reference for the DSC workflow.

The script requires MATLAB with the TEOS-10 GSW toolbox and the Seawater toolbox function `sw_dist`. It uses a red-blue diverging colormap. The local script currently calls `redblue(200)`; if `redblue` is unavailable, install the `slanCM` colormap package and replace that line with a similar diverging map such as `slanCM('RdBu')`.

