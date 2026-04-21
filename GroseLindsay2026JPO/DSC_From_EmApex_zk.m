% Read EM-APEX data and calculate diapycnal spiciness curvature (DSC).
%
% This script is intentionally short and follows the Grose et al. (2026)
% author-code workflow for EM-APEX/profiling-float data:
%   1. Read temperature, practical salinity, pressure, longitude and latitude.
%   2. Convert SP and in-situ temperature to Absolute Salinity (SA) and
%      Conservative Temperature (CT) with TEOS-10 GSW routines.
%   3. Calculate spiciness tau and potential density anomaly sigma0.
%   4. Interpolate SA and CT from pressure coordinates to a regular sigma0
%      grid. DSC is a diapycnal derivative, so density coordinates are the
%      natural coordinates for the calculation.
%   5. Smooth SA and CT on the sigma0 grid with a 41-point Blackman window,
%      matching the author EM-APEX code. This suppresses small pressure-grid
%      noise and weak density inversions that otherwise create unrealistically
%      large second derivatives.
%   6. Calculate DSC with finite differences:
%
%          tau        = spiciness0(SA, CT)
%          first_der  = d tau / d sigma0
%          DSC        = d(first_der) / d sigma0
%                     = d^2 tau / d sigma0^2
%
%      In discrete form, for sigma0 grid spacing Delta_sigma:
%
%          dtau_dsigma(k) = (tau(k+1) - tau(k)) / Delta_sigma(k)
%          DSC(k+1)       = (dtau_dsigma(k+1) - dtau_dsigma(k)) / Delta_sigma(k)
%
%      The result has units m^3 kg^-1, as in Grose et al. (2026).
%   7. Plot DSC with a red-blue diverging colormap and fixed color limits
%      [-150, 150], so negative and positive curvature have symmetric visual
%      weight and zero lies near the center of the colorbar.

clear; clc; close all;

ncFilePath = 'em_apex_9971.nc';

% Regular density-coordinate grid used for DSC.  The values are sigma0
% anomaly in kg m^-3, not in-situ density.  A 0.001 spacing gives fine
% density resolution while keeping the derivative numerically stable after
% smoothing.
sigmaGrid = (26.0:0.001:27.5)';

% Same smoothing-window length used in the paper author's EM-APEX DSC code.
% The window is applied along the density axis, not horizontally.
smoothWindow = 41;

%% Read variables
temp = double(ncread(ncFilePath,'temperature'));
SP = double(ncread(ncFilePath,'salinity'));
lat = double(ncread(ncFilePath,'lat'));
lon = double(ncread(ncFilePath,'lon'));
pres = double(ncread(ncFilePath,'pressure'));
profile = double(ncread(ncFilePath,'profile'));

pres = pres(:);
lat = lat(:)';
lon = lon(:)';
profile = profile(:)';
[nz,nx] = size(temp);
fprintf('File: %s\n', ncFilePath);
fprintf('Input grid: %d pressure levels x %d profiles\n', nz, nx);

%% Convert profile positions to cumulative distance and interpolate to 1-km spacing
% The NetCDF file stores profiles along a float track.  sw_dist converts the
% lon/lat positions to segment lengths in km.  The variables are then put on
% a uniform 1-km horizontal grid, which makes the section plots visually even.
[dx,~] = sw_dist(lat,lon,'km');
dist = [0, cumsum(dx(:)')];
[dist,uniqueIdx] = unique(dist,'stable');

temp = temp(:,uniqueIdx);
SP = SP(:,uniqueIdx);
lat = lat(uniqueIdx);
lon = lon(uniqueIdx);
profile = profile(uniqueIdx);

xq = 0:1:floor(max(dist));
tempDepth = interp1(dist,temp',xq,'linear')';
SPDepth = interp1(dist,SP',xq,'linear')';
latInterp = interp1(dist,lat,xq,'linear');
lonInterp = interp1(dist,lon,xq,'linear');
nxq = numel(xq);
nrho = numel(sigmaGrid);

%% Calculate pressure-grid fields and remap SA/CT to density space
SAdepth = nan(nz,nxq);
CTdepth = nan(nz,nxq);
tauDepth = nan(nz,nxq);
sigma0Depth = nan(nz,nxq);
N2out = nan(nz-1,nxq);

% Density-grid SA/CT are the inputs to the author-style DSC calculation.
SAgrid = nan(nrho,nxq);
CTgrid = nan(nrho,nxq);

for ix = 1:nxq
    % TEOS-10 conversions.  SA and CT are preferred over practical salinity
    % and in-situ temperature for density and spiciness calculations.
    [SA,~] = gsw_SA_from_SP(SPDepth(:,ix),pres,lonInterp(ix),latInterp(ix));
    CT = gsw_CT_from_t(SA,tempDepth(:,ix),pres);
    tau = gsw_spiciness0(SA,CT);
    sigma0 = gsw_sigma0(SA,CT);
    [N2,~] = gsw_Nsquared(SA,CT,pres,latInterp(ix));

    SAdepth(:,ix) = SA;
    CTdepth(:,ix) = CT;
    tauDepth(:,ix) = tau;
    sigma0Depth(:,ix) = sigma0;
    N2out(:,ix) = N2;

    % Remap each profile from pressure to sigma0.  Small density inversions
    % can make sigma0 non-monotonic, so sort by sigma0 first and remove
    % duplicate density values before interp1.
    good = isfinite(sigma0) & isfinite(SA) & isfinite(CT);
    if nnz(good) > 3
        [sigmaSorted,sortIdx] = sort(sigma0(good));
        SAsorted = SA(good);
        CTsorted = CT(good);
        SAsorted = SAsorted(sortIdx);
        CTsorted = CTsorted(sortIdx);
        [sigmaUnique,uniqueIdx2] = unique(sigmaSorted,'stable');
        if numel(sigmaUnique) > 3
            SAgrid(:,ix) = interp1(sigmaUnique,SAsorted(uniqueIdx2),sigmaGrid,'linear',NaN);
            CTgrid(:,ix) = interp1(sigmaUnique,CTsorted(uniqueIdx2),sigmaGrid,'linear',NaN);
        end
    end
end

%% Smooth on the density grid and calculate DSC
% The DSC is a second derivative, so it amplifies noise.  The paper author's
% EM-APEX code first smooths SA and CT with a Blackman window, then calculates
% spiciness and finite differences.  nan_blackman_filter keeps gaps as NaN
% where too little valid data contribute to the window.
SAgridFilt = nan_blackman_filter(SAgrid,smoothWindow);
CTgridFilt = nan_blackman_filter(CTgrid,smoothWindow);

% Core DSC formula:
%     DSC = d/dsigma0(d tau / d sigma0)
% where tau = gsw_spiciness0(SA,CT).
tauGrid = gsw_spiciness0(SAgridFilt,CTgridFilt);

% First derivative of spiciness along density surfaces.
dsigma = diff(sigmaGrid,1,1);
dtau = diff(tauGrid,1,1);
dtau_dsigma = dtau ./ dsigma;

% Second derivative.  It is assigned to 2:end-1 because two finite-difference
% operations lose one point at each edge of the vertical/density axis.
DSCout = nan(nrho,nxq);
DSCout(2:end-1,:) = diff(dtau_dsigma,1,1) ./ dsigma(1:end-1,:);

fprintf('DSC finite min/max: %.3f %.3f m^3/kg\n', ...
    min(DSCout(:),[],'omitnan'), max(DSCout(:),[],'omitnan'));
q = prctile(DSCout(isfinite(DSCout)),[1 5 50 95 99]);
fprintf('DSC percentiles [1 5 50 95 99]: %.2f %.2f %.2f %.2f %.2f m^3/kg\n', q);

%% Plot settings
% A 1500 x 650 window is less flattened than the original 1800 x 500 layout
% and gives the density-coordinate interleaving bands enough vertical space.
pfigure = [80,80,1500,650];
p1 = [0.08,0.14,0.78,0.74];
p2 = [0.89,0.14,0.025,0.74];
fsize = 16;
fname = 'Arial';
ticklen = [0.004 0.01];

%% Spiciness Curvature: author-style density-coordinate plot
hf = figure('Name','Spiciness Curvature');
hs = axes(hf);
imagesc(hs,xq,sigmaGrid,DSCout);
set(hs,'YDir','reverse');
axis(hs,'tight');
xlabel(hs,'Distance (km)');
ylabel(hs,'\sigma_0 (kg m^{-3})');
title(hs,'Spiciness Curvature');
hc = colorbar(hs);
ylabel(hc,'DSC (m^3 kg^{-1})');

% Red-blue diverging map.  caxis([-150 150]) forces a symmetric range:
%   DSC <= -150  -> deepest blue
%   DSC = 0      -> white/light center
%   DSC >= 150   -> deepest red
% This makes positive and negative curvature directly comparable.
colormap(hs,redblue(200));
caxis(hs,[-150 150]);
set(hf,'Position',pfigure);
set(hs,'Position',p1,'LineWidth',1,'TickDir','out','FontSize',fsize, ...
    'FontName',fname,'TickLength',ticklen,'XAxisLocation','top');
set(hc,'Position',p2,'LineWidth',1,'TickDir','out');

%% Supporting pressure-coordinate figures
plot_section(xq,pres,sigma0Depth,'Sigma0','\sigma_0 (kg m^{-3})',jet(200),[]);
plot_section(xq,pres,tauDepth,'Spiciness','Spiciness',jet(200),[]);
plot_section(xq,pres(1:end-1),N2out,'Buoyancy Frequency','N^2 (s^{-2})',jet(200),[]);

%% Local helpers
function out = nan_blackman_filter(data,windowSize)
    % NaN-aware Blackman smoothing along rows.  This is equivalent to a
    % convolution with a Blackman window, but the denominator is the local
    % valid-data weight, so isolated NaNs do not contaminate the full column.
    if mod(windowSize,2) == 0
        error('windowSize must be odd.');
    end
    w = blackman(windowSize);
    w = w ./ sum(w);
    out = nan(size(data));
    for j = 1:size(data,2)
        col = data(:,j);
        valid = isfinite(col);
        work = col;
        work(~valid) = 0;
        numerator = conv(work,w,'same');
        denominator = conv(double(valid),w,'same');
        filtered = numerator ./ denominator;
        filtered(denominator < 0.5) = NaN;
        out(:,j) = filtered;
    end
end

function plot_section(x,y,z,figName,cbarLabel,cmap,climVals)
    hf = figure('Name',figName);
    hs = axes(hf);
    imagesc(hs,x,y,z);
    set(hs,'YDir','reverse');
    axis(hs,'tight');
    xlabel(hs,'Distance (km)');
    ylabel(hs,'Pressure (dbar)');
    title(hs,figName);
    hc = colorbar(hs);
    ylabel(hc,cbarLabel);
    colormap(hs,cmap);
    if ~isempty(climVals)
        caxis(hs,climVals);
    end
    set(hf,'Position',[80,80,1500,650]);
    set(hs,'Position',[0.08,0.14,0.78,0.74],'LineWidth',1, ...
        'TickDir','out','FontSize',16,'FontName','Arial', ...
        'TickLength',[0.004 0.01],'XAxisLocation','top');
    set(hc,'Position',[0.89,0.14,0.025,0.74],'LineWidth',1,'TickDir','out');
end
