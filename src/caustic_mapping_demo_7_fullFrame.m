%% caustic_mapping_demo.m
% Poisson-based caustic mapping + surface reconstruction + diagnostics.
%
% Coordinate convention (consistent throughout this file):
%   z points upward.
%   Incident light propagates along -z, from air (n1=1) into medium (n2=eta).
%   Refracting surface is z = h(x,y), with h measured as a signed z-height.
%   Target screen is the plane z = -Hscreen.
%   Thus the vertical distance from surface to screen is V = Hscreen + h.
%
% The mapping stage is a periodic-grid numerical prototype; it is NOT the
% paper's triangular-mesh FEM implementation. The surface stage uses a
% finite-difference Neumann Poisson solver. Diagnostic plots explicitly test
% mapping Jacobian, inverse-map coverage, target-gradient integrability,
% Poisson residual, corner symmetry, and independent Snell-law ray tracing.
%
% Requires MATLAB R2019b or later (script-local functions, tiledlayout,
% scatteredInterpolant). Some diagnostics use implicit expansion.

clear; close all; clc;

%% -------------------- User-editable parameters -------------------------
P.aperture_mm       = 120;       % incident-plane computational width
P.screen_width_mm   = 100;       % target screen width
P.N                 = 128;       % grid resolution (try 128, then 256)
P.ring_radii_mm     = [10 20 30 40];
P.line_FWHM_mm      = 4;
P.contrast          = 0.20;      % legacy parameter (unused in this version)
P.maxIterations     = 300;
P.relTol            = 2e-3;
P.initialStep       = 0.15;
P.minStep           = 1e-9;     % numerical line-search minimum
P.maxBacktracks     = 28;       % allow line search to reach P.minStep
P.plotEvery         = 10;        % console logging interval (debug mode)
P.showDebug         = true;     % true: detailed legacy diagnostic figures/tables
P.showMappingProgress = true;  % show Fig.6-style mapping snapshots
P.snapshotSteps     = [0 1 3 5 10 20]; % accepted mapping updates; final added automatically
P.mapLineSpacing_mm = 1.5;       % dense isoparametric grid
P.mapProgressZoom = 1.0;           % 1 = show FULL 100-mm screen; >1 crops center
P.mapDisplayMagnification = 1; % DISPLAY ONLY; 1 = true geometry, 12 = 12x displacement
P.rayOversample     = 4;         % ray-trace samples per direction relative to Ns
P.sourceMode        = 'uniform'; % 'uniform' or 'custom'

% Target-pattern parameters
P.targetMode             = 'image';   % 'rings' or 'image'
P.targetContrast         = 0.50;      % used by both rings and image targets
P.targetImageFile        = 'fudan_logo.png'; % raster image file (PNG/JPG/TIF/BMP)
P.targetAutoCrop         = true;      % crop around non-background content
P.targetCropPaddingFrac  = 0.08;      % padding relative to cropped size
P.targetForegroundPolarity = 'auto';  % 'auto', 'dark', or 'bright'
P.targetThreshold        = 0.50;      % threshold after normalization to [0,1]
P.targetSmoothSigma_px   = 1.0;       % Gaussian smoothing before resize (pixels); 0 = none
P.targetFlatOutsideMode  = 'circle';  % 'none' or 'circle'
P.targetOuterRadius_mm   = 45;
P.targetCircleTaper_mm   = 1.5;       % smooth transition to C=1 near support boundary
P.targetGridSmoothSigma_px = 0.75;   % final-grid smoothing; reduce image aliasing
P.targetFlipVertical    = true;      % image rows run down; physical v axis runs up

% Surface parameters
P.Hscreen_mm        = 100;       % screen is z = -Hscreen
P.refractiveIndex   = 1.33;      % refractive medium index; air index = 1
P.surfaceAperture_mm= 96;        % physical surface width
P.maxSurfaceIter    = 40;
P.surfaceTol_mm     = 1e-5;
P.relaxH            = 0.35;
P.cornerPatch       = 5;         % corner diagnostic patch width in grid points

%% -------------------- Stage 1: target and mapping ----------------------
N = P.N;
W = P.screen_width_mm;
du = W/N;                         % half-open periodic grid
u1 = -W/2 + (0:N-1)*du;
[U,V] = meshgrid(u1,u1);

% Incident-plane grid. Keep the same number of samples but a different width.
dxSrc = P.aperture_mm/N;
xGrid = -P.aperture_mm/2 + (0:N-1)*dxSrc;
yGrid = xGrid;

% Build target field C(u,v). For 'image' mode, the helper keeps the
% normalized target exactly equal to 1 outside the prescribed support mask
% (e.g. outside the emblem outer circle), while preserving global mean(C)=1.
[C,targetInfo] = buildTargetField(P,U,V,u1);

switch lower(P.sourceMode)
    case 'uniform'
        Lgrid = ones(N,N);
    case 'custom'
        [Xsrc,Ysrc] = meshgrid(xGrid,yGrid);
        Lgrid = 1 + 0.25*cos(2*pi*Xsrc/P.aperture_mm).*cos(2*pi*Ysrc/P.aperture_mm);
        Lgrid = max(Lgrid,1e-6);
        Lgrid = Lgrid * (N*N/sum(Lgrid(:)));
    otherwise
        error('Unknown P.sourceMode. Use ''uniform'' or ''custom''.');
end

% Initial inverse map p(u,v) = (x(u,v), y(u,v)).
Xmap = U;
Ymap = V;

% Periodic Fourier wave numbers.
k = (2*pi/W)*[0:(N/2-1), -N/2:-1];
[KX,KY] = meshgrid(k,k);
K2 = KX.^2 + KY.^2;
K2(1,1) = 1;

history.relRMS = nan(P.maxIterations,1);
history.outsideFraction = nan(P.maxIterations,1);
history.minJ = nan(P.maxIterations,1);
history.maxJ = nan(P.maxIterations,1);
history.acceptedStep = nan(P.maxIterations,1);
mappingStopReason = 'Maximum iterations reached';

% Mapping states, indexed by number of accepted updates (0 = identity).
snap.steps = 0;
snap.X = {Xmap};
snap.Y = {Ymap};

fprintf('Stage 1: mapping iteration, N=%d, screen width=%.1f mm\n',N,W);
if strcmpi(P.targetMode,'image')
    fprintf('  Target mode: image (%s)\n', targetInfo.imageFile);
    if isfield(targetInfo,'supportFraction')
        fprintf('  Flat-background support fraction: %.2f%%\n',100*targetInfo.supportFraction);
    end
end
for it = 1:P.maxIterations
    [J,D,Lmap,outside] = mappingError(Xmap,Ymap,U,V,xGrid,yGrid,Lgrid,C);
    relRMS = sqrt(mean(D(:).^2))/max(sqrt(mean(C(:).^2)),eps);
    history.relRMS(it) = relRMS;
    history.outsideFraction(it) = mean(outside(:));
    history.minJ(it) = min(J(:));
    history.maxJ(it) = max(J(:));

    if P.showDebug && (mod(it-1,P.plotEvery)==0 || it==1)
        fprintf('map it=%3d  relRMS=%.4g  outside=%.2f%%  minJ=%.4g\n', ...
            it,relRMS,100*mean(outside(:)),min(J(:)));
    end
    if relRMS < P.relTol
        mappingStopReason = 'Tolerance reached';
        fprintf('Mapping stopping criterion reached at iteration %d.\n',it);
        break;
    end

    % Solve Laplacian(phi) = -D (zero-mean source for periodic solvability).
    D0 = D - mean(D(:));
    phiHat = fft2(D0)./K2;
    phiHat(1,1) = 0;
    phi = real(ifft2(phiHat));
    gx = real(ifft2(1i*KX.*fft2(phi)));
    gy = real(ifft2(1i*KY.*fft2(phi)));

    step = P.initialStep;
    accepted = false;
    for bt = 1:P.maxBacktracks
        Xtry = Xmap + step*gx;
        Ytry = Ymap + step*gy;
        [Jtry,Dtry] = mappingError(Xtry,Ytry,U,V,xGrid,yGrid,Lgrid,C);
        errTry = sqrt(mean(Dtry(:).^2));
        if all(isfinite(Jtry(:))) && min(Jtry(:)) > 1e-5 && errTry < sqrt(mean(D(:).^2))
            Xmap = Xtry; Ymap = Ytry;
            accepted = true;
            history.acceptedStep(it) = step;
            if P.showMappingProgress && ismember(it,P.snapshotSteps)
                snap.steps(end+1) = it;
                snap.X{end+1} = Xmap;
                snap.Y{end+1} = Ymap;
            end
            break;
        end
        step = step/2;
        if step < P.minStep, break; end
    end
    if ~accepted
        mappingStopReason = 'Line search stalled';
        warning(['Mapping line search stalled at iteration %d (relRMS=%.6g). ' ...
                 'No strictly decreasing positive-J step above %.1g was found. ' ...
                 'This is not convergence; consider smoother target or a finer grid.'], ...
                 it,relRMS,P.minStep);
        break;
    end
end

last = find(isfinite(history.relRMS),1,'last');
if isempty(last), last = 1; end
fields = fieldnames(history);
for ii = 1:numel(fields)
    tmp = history.(fields{ii});
    history.(fields{ii}) = tmp(1:last);
end
[J,D,Lmap,outside] = mappingError(Xmap,Ymap,U,V,xGrid,yGrid,Lgrid,C);

% Capture the final accepted mapping state, even if convergence occurs early.
acceptedSteps = sum(isfinite(history.acceptedStep));
if P.showMappingProgress && snap.steps(end) ~= acceptedSteps
    snap.steps(end+1) = acceptedSteps;
    snap.X{end+1} = Xmap;
    snap.Y{end+1} = Ymap;
end

figure('Name','01 Mapping summary','Color','w');
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
nexttile; imagesc(u1,u1,C); axis image xy; colorbar; title('Target C');
nexttile; imagesc(u1,u1,Lmap.*J); axis image xy; colorbar; title('Mapping prediction LJ');
nexttile; imagesc(u1,u1,D); axis image xy; colorbar; title('Residual LJ-C');
nexttile; semilogy(0:last-1,history.relRMS,'o-'); grid on;
xlabel('Mapping evaluations'); ylabel('Relative RMS'); title('Convergence');

% Isoparametric lines and error snapshots, corresponding to paper Fig. 6.
if P.showMappingProgress
    nSnap = numel(snap.steps);
    lineStride = max(1,round(P.mapLineSpacing_mm/du));
    lineIdx = unique([1:lineStride:N N]);
    viewHalfWidth = (W/2)/P.mapProgressZoom;  % use W/2 for full physical field
    dScale = max(abs(C(:)-1));
    dScale = max(dScale,eps);
    figure('Name','02 Mapping iteration snapshots','Color','w', ...
        'Units','normalized','Position',[0.03 0.10 0.94 0.72]);
    tiledlayout(2,nSnap,'Padding','compact','TileSpacing','compact');
    for jSnap = 1:nSnap
        Xm = snap.X{jSnap}; Ym = snap.Y{jSnap};
        % DISPLAY ONLY: p_display = q + magnification*(p-q).
        % This can create apparent grid intersections even if actual J > 0.
        % Set P.mapDisplayMagnification=1 for physically faithful geometry.
        xView = U + P.mapDisplayMagnification*(Xm-U);
        yView = V + P.mapDisplayMagnification*(Ym-V);
        nexttile(jSnap); hold on;
        for g = lineIdx
            plot(xView(:,g),yView(:,g),'k-','LineWidth',0.42);
            plot(xView(g,:),yView(g,:),'k-','LineWidth',0.42);
        end
        axis image; xlim([-viewHalfWidth viewHalfWidth]);
        ylim([-viewHalfWidth viewHalfWidth]);
        title(sprintf('%d updates',snap.steps(jSnap)));
        if jSnap == 1, ylabel('Isoparametric lines'); end
        [~,Dj] = mappingError(Xm,Ym,U,V,xGrid,yGrid,Lgrid,C);
        nexttile(nSnap+jSnap);
        imagesc(u1,u1,Dj,[-dScale dScale]); axis image xy;
        xlim([-viewHalfWidth viewHalfWidth]);
        ylim([-viewHalfWidth viewHalfWidth]);
        colormap(gca,parula); % signed error: uniform scale across all steps
        if jSnap == 1, ylabel('Residual LJ-C'); end
        xlabel('u (mm)');
    end
    sgtitle(sprintf('Mapping progress (displacement magnified %gx; %g-mm screen)', ...
        P.mapDisplayMagnification,W));
end

% Optional technical diagnostics; these arrays are ALWAYS computed.
if P.showDebug
    figure('Name','DEBUG Mapping diagnostics','Color','w');
    tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
    nexttile; imagesc(u1,u1,J); axis image xy; colorbar; title('Jacobian J');
    nexttile; imagesc(u1,u1,outside); axis image xy; colorbar; title('Outside source grid');
    nexttile; imagesc(u1,u1,hypot(Xmap-U,Ymap-V)); axis image xy; colorbar;
    title('Mapping displacement (mm)');
    stride = 6;
    rows = 1:stride:N; cols = rows;
    figure('Name','DEBUG Mapping displacement vector field','Color','w');
    quiver(U(rows,cols),V(rows,cols), ...
        10*(Xmap(rows,cols)-U(rows,cols)), ...
        10*(Ymap(rows,cols)-V(rows,cols)),0);
    axis image; grid on; title('Displacement vectors (10x magnified)');
end

fprintf('\nMapping diagnostics:\n');
fprintf('  Stop reason: %s\n',mappingStopReason);
fprintf('  Final relative RMS error: %.6g\n',history.relRMS(end));
fprintf('  Outside source-grid fraction: %.3f%%\n',100*mean(outside(:)));
fprintf('  Jacobian min/max: %.6g / %.6g\n',min(J(:)),max(J(:)));
fprintf('  RMS displacement: %.6g mm\n',sqrt(mean((Xmap(:)-U(:)).^2+(Ymap(:)-V(:)).^2)));
fprintf('  Note: J>0 is necessary, not sufficient, for global one-to-one mapping.\n');

%% -------------------- Stage 2: inverse map on physical surface ---------
fprintf('\nStage 2: inverse mapping and surface reconstruction...\n');
Hscreen = P.Hscreen_mm;
eta = P.refractiveIndex;
aperture = P.surfaceAperture_mm;
Ns = N;
xs = linspace(-aperture/2,aperture/2,Ns);
ys = xs;
dxs = xs(2)-xs(1); dys = ys(2)-ys(1);
[XS,YS] = meshgrid(xs,ys);

% Convex-hull coverage diagnostic. It is only a coverage test, not proof of
% global injectivity. Do not silently rely on nearest extrapolation without
% reporting how much of the surface grid lies outside the hull.
validMap = isfinite(Xmap(:)) & isfinite(Ymap(:));
try
    hullIdx = convhull(Xmap(validMap),Ymap(validMap));
    xm = Xmap(validMap); ym = Ymap(validMap);
    insideHull = inpolygon(XS,YS,xm(hullIdx),ym(hullIdx));
catch ME
    warning('Convex-hull coverage diagnostic failed: %s',ME.message);
    insideHull = false(size(XS));
end
outsideHullFraction = mean(~insideHull(:));

Fu = scatteredInterpolant(Xmap(:),Ymap(:),U(:),'linear','nearest');
Fv = scatteredInterpolant(Xmap(:),Ymap(:),V(:),'linear','nearest');
US = Fu(XS,YS);
VS = Fv(XS,YS);
dispMap = hypot(US-XS,VS-YS);

fprintf('Inverse-map convex-hull coverage: %.2f%% inside, %.2f%% outside.\n', ...
    100*(1-outsideHullFraction),100*outsideHullFraction);
if outsideHullFraction > 0.005
    warning('More than 0.5%% of surface grid lies outside mapping convex hull; nearest extrapolation may distort the surface.');
end

if P.showDebug
figure('Name','Inverse map on surface grid','Color','w');
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
nexttile; imagesc(xs,ys,US-XS); axis image xy; colorbar; title('u(x,y)-x'); xlabel('x (mm)'); ylabel('y (mm)');
nexttile; imagesc(xs,ys,VS-YS); axis image xy; colorbar; title('v(x,y)-y'); xlabel('x (mm)'); ylabel('y (mm)');
nexttile; imagesc(xs,ys,dispMap); axis image xy; colorbar; title('Inverse-map displacement (mm)'); xlabel('x (mm)'); ylabel('y (mm)');
nexttile; imagesc(xs,ys,insideHull); axis image xy; colorbar; title('Inside mapping convex hull'); xlabel('x (mm)'); ylabel('y (mm)');
end

% Corner displacement is useful for identifying asymmetry before surface solve.
m = min(P.cornerPatch,floor(Ns/2));
cornerNames = {'Bottom-left';'Bottom-right';'Top-left';'Top-right'};
cornerDisp = [mean(dispMap(1:m,1:m),'all'); ...
    mean(dispMap(1:m,end-m+1:end),'all'); ...
    mean(dispMap(end-m+1:end,1:m),'all'); ...
    mean(dispMap(end-m+1:end,end-m+1:end),'all')];
if P.showDebug
    disp(table(cornerNames,cornerDisp,'VariableNames',{'Corner','MeanInverseMapDisplacement_mm'}));
end

%% -------------------- Stage 3: solve surface fixed point ---------------
% Physical derivation for this script's convention:
%   surface z=h(x,y), screen z=-H, V=H+h, r=sqrt(|q-p|^2+V^2).
% For a vertical incident ray from air (n1=1) refracted into n2=eta,
% Snell's law gives grad(h) = (q-p)/(V-r/eta).
% This is written explicitly for the user's z-up / light -z convention;
% it is not copied blindly from a formula using a different h or eta convention.

h = zeros(Ns,Ns);
Apoisson = makeNeumannLaplacianSymmetric(Ns,dxs,dys);
surfaceHistory = nan(P.maxSurfaceIter,1);
poissonResidualHistory = nan(P.maxSurfaceIter,1);

for itS = 1:P.maxSurfaceIter
    duRay = US-XS;
    dvRay = VS-YS;
    rho2 = duRay.^2+dvRay.^2;
    verticalDist = Hscreen+h;  % surface z=h, screen z=-Hscreen
    if any(verticalDist(:) <= 0)
        error('Some surface points are at or below the screen: Hscreen+h must be positive.');
    end
    rayLength = sqrt(rho2+verticalDist.^2);
    kSnell = verticalDist-rayLength./eta;
    if any(kSnell(:) <= 0) || any(~isfinite(kSnell(:)))
        error('Invalid Snell denominator. Check refractive index and geometry.');
    end
    Nx = duRay./kSnell;
    Ny = dvRay./kSnell;
    [Nx_x,~] = gradient(Nx,dxs,dys);
    [~,Ny_y] = gradient(Ny,dxs,dys);
    divN = Nx_x+Ny_y;

    [hNew,poissonInfo] = solvePoissonNeumann(divN,Apoisson,Ns);
    poissonResidualHistory(itS) = poissonInfo.relativeResidual;
    hUpdated = (1-P.relaxH).*h + P.relaxH.*hNew;
    dhRMS = sqrt(mean((hUpdated(:)-h(:)).^2));
    surfaceHistory(itS) = dhRMS;
    h = hUpdated;

    if mod(itS,5)==0 || itS==1
        fprintf('surface it=%2d  RMS(dh)=%.4g mm  relief=%.4g mm  Poisson relres=%.3g\n', ...
            itS,dhRMS,max(h(:))-min(h(:)),poissonInfo.relativeResidual);
    end
    if dhRMS < P.surfaceTol_mm
        fprintf('Surface iteration stopping criterion reached at iteration %d.\n',itS);
        break;
    end
end
lastS = find(isfinite(surfaceHistory),1,'last');
if isempty(lastS), lastS=1; end
surfaceHistory = surfaceHistory(1:lastS);
poissonResidualHistory = poissonResidualHistory(1:lastS);

%% -------------------- Stage 4: surface diagnostics ---------------------
[h_x,h_y] = gradient(h,dxs,dys);
slopeMag = hypot(h_x,h_y);
verticalDist = Hscreen+h;
rayLength = sqrt((US-XS).^2+(VS-YS).^2+verticalDist.^2);
kSnell = verticalDist-rayLength./eta;
Nx = (US-XS)./kSnell;
Ny = (VS-YS)./kSnell;
errGrad = hypot(h_x-Nx,h_y-Ny);

% Integrability: if N=(Nx,Ny) were exactly grad(h), curl(N)=dNy/dx-dNx/dy=0.
[Ny_x,~] = gradient(Ny,dxs,dys);
[~,Nx_y] = gradient(Nx,dxs,dys);
curlN = Ny_x-Nx_y;

maskInterior = false(Ns,Ns);
if Ns > 8, maskInterior(4:end-3,4:end-3)=true; else, maskInterior(:)=true; end
errInterior = errGrad(maskInterior);

fprintf('\nSurface diagnostics:\n');
fprintf('  Height range: [%.6g, %.6g] mm\n',min(h(:)),max(h(:)));
fprintf('  Surface relief: %.6g mm\n',max(h(:))-min(h(:)));
fprintf('  Maximum slope magnitude: %.6g\n',max(slopeMag(:)));
fprintf('  Maximum slope angle: %.6g deg\n',atan(max(slopeMag(:)))*180/pi);
fprintf('  Gradient mismatch RMS whole/interior: %.6g / %.6g\n', ...
    sqrt(mean(errGrad(:).^2)),sqrt(mean(errInterior(:).^2)));
fprintf('  Gradient mismatch max: %.6g\n',max(errGrad(:)));
if P.showDebug
fprintf('  Target-field curl RMS/max: %.6g / %.6g (1/mm)\n', ...
    sqrt(mean(curlN(:).^2)),max(abs(curlN(:))));
fprintf('  Final Poisson relative residual: %.6g\n',poissonResidualHistory(end));
end

cornerHeight = [mean(h(1:m,1:m),'all'); ...
    mean(h(1:m,end-m+1:end),'all'); ...
    mean(h(end-m+1:end,1:m),'all'); ...
    mean(h(end-m+1:end,end-m+1:end),'all')];
cornerTable = table(cornerNames,cornerHeight,cornerDisp, ...
    'VariableNames',{'Corner','MeanHeight_mm','MeanInverseMapDisplacement_mm'});
if P.showDebug
    fprintf('\nCorner comparison (note MATLAB row 1 corresponds to minimum y):\n');
    disp(cornerTable);
end

figure('Name','03 Reconstructed surface','Color','w');
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
nexttile; imagesc(xs,ys,h); axis image xy; colorbar;
title('Surface height h (mm)'); xlabel('x (mm)'); ylabel('y (mm)');
nexttile;
surf(XS,YS,h,'EdgeColor','none','FaceColor','interp'); shading interp;
view(40,30); grid on; box on; colorbar;
xlabel('x (mm)'); ylabel('y (mm)'); zlabel('h (mm)');
title('Surface (vertical scale exaggerated)');
hMin = min(h(:)); hMax = max(h(:));
zMargin = 0.08*max(hMax-hMin,eps);
zlim([hMin-zMargin hMax+zMargin]); pbaspect([1 1 0.45]);
nexttile; imagesc(xs,ys,slopeMag); axis image xy; colorbar;
title('Surface slope |grad h|'); xlabel('x (mm)'); ylabel('y (mm)');

if P.showDebug
    figure('Name','DEBUG Surface diagnostics','Color','w');
    tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
    nexttile; imagesc(xs,ys,errGrad); axis image xy; colorbar;
    title('|grad h - N|');
    nexttile; imagesc(xs,ys,curlN); axis image xy; colorbar;
    title('curl(N)');
    nexttile; semilogy(surfaceHistory,'o-'); grid on;
    xlabel('Iteration'); title('RMS height update (mm)');
    nexttile; semilogy(poissonResidualHistory,'s-'); grid on;
    xlabel('Iteration'); title('Poisson relative residual');
    figure('Name','DEBUG Corner heights','Color','w');
    bar(categorical(cornerNames),cornerHeight); grid on;
    ylabel('Mean h (mm)');
end

[maxErr,idxMax] = max(errGrad(:));
[rowMax,colMax] = ind2sub(size(errGrad),idxMax);
fprintf('  Maximum gradient mismatch at (x,y)=(%.6f, %.6f) mm, error=%.6g\n', ...
    XS(rowMax,colMax),YS(rowMax,colMax),maxErr);

%% -------------------- Stage 5: independent Snell ray trace -------------
% Independent vector Snell law: incident air ray d_i=(0,0,-1), surface z=h.
% Surface normal toward incident air is n=(-h_x,-h_y,1)/sqrt(1+|grad h|^2).
% The trace is deliberately independent of the algebraic slope reconstruction.
fprintf('\nStage 5: independent ray-tracing validation...\n');
n1 = 1.0; n2 = eta;
normalNorm = sqrt(h_x.^2+h_y.^2+1);
normalX = -h_x./normalNorm;
normalY = -h_y./normalNorm;
normalZ = 1./normalNorm;
incX = zeros(size(h)); incY = incX; incZ = -ones(size(h));

dotIN = incX.*normalX+incY.*normalY+incZ.*normalZ;
flipMask = dotIN > 0;
normalX(flipMask) = -normalX(flipMask);
normalY(flipMask) = -normalY(flipMask);
normalZ(flipMask) = -normalZ(flipMask);
cosI = -(incX.*normalX+incY.*normalY+incZ.*normalZ);
cosI = max(0,min(1,cosI));
mu = n1/n2;
sin2T = mu^2.*(1-cosI.^2);
tir = sin2T > 1;
cosT = sqrt(max(0,1-sin2T));
dirX = mu.*incX+(mu.*cosI-cosT).*normalX;
dirY = mu.*incY+(mu.*cosI-cosT).*normalY;
dirZ = mu.*incZ+(mu.*cosI-cosT).*normalZ;

% Screen z=-Hscreen; surface z=h, so t=(-Hscreen-h)/dirZ.
t = (-Hscreen-h)./dirZ;
valid = ~tir & isfinite(t) & (t>0) & (dirZ<0);
xHit = XS+t.*dirX;
yHit = YS+t.*dirY;
rayError = hypot(xHit-US,yHit-VS);
rayError(~valid)=NaN;
validErrors = rayError(valid);
if isempty(validErrors)
    warning('No valid rays reach the screen. Check geometry and refraction convention.');
else
    fprintf('  Valid rays: %.2f%%\n',100*mean(valid(:)));
    fprintf('  Landing error RMS / median / max: %.6g / %.6g / %.6g mm\n', ...
        sqrt(mean(validErrors.^2)),median(validErrors),max(validErrors));
end

if P.showDebug
    edgeWidth = 5;
    interiorMask = false(size(rayError));
    interiorMask(edgeWidth+1:end-edgeWidth, ...
                 edgeWidth+1:end-edgeWidth) = true;
    edgeMask = ~interiorMask;
    validInterior = interiorMask & valid & isfinite(rayError);
    validEdge = edgeMask & valid & isfinite(rayError);
    if any(validInterior(:)) && any(validEdge(:))
        fprintf('  Ray landing RMS interior / boundary: %.6g / %.6g mm\n', ...
            sqrt(mean(rayError(validInterior).^2)), ...
            sqrt(mean(rayError(validEdge).^2)));
    end
    figure('Name','DEBUG Independent ray-tracing errors','Color','w');
    tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
    nexttile; imagesc(xs,ys,xHit-US); axis image xy; colorbar; title('x hit - u');
    nexttile; imagesc(xs,ys,yHit-VS); axis image xy; colorbar; title('y hit - v');
    nexttile; imagesc(xs,ys,rayError); axis image xy; colorbar; title('Landing error (mm)');
end

%% Stage 6: independently traced screen illumination (geometric optics)
% Re-trace a denser grid of equal-area surface patches using the surface
% height and its gradient. Deposit each patch's incident power onto screen
% pixels with bilinear (cloud-in-cell) splatting; NO target mapping US,VS.
Nr = Ns*P.rayOversample;
dsRay = aperture/Nr;
xr = -aperture/2 + ((0:Nr-1)+0.5)*dsRay;
[XR,YR] = meshgrid(xr,xr);
hR  = interp2(xs,ys,h,XR,YR,'linear');
hxR = interp2(xs,ys,h_x,XR,YR,'linear');
hyR = interp2(xs,ys,h_y,XR,YR,'linear');
normR = sqrt(1+hxR.^2+hyR.^2);
nRx = -hxR./normR; nRy = -hyR./normR; nRz = 1./normR;
cosIR = nRz; % dot((0,0,-1), n) = -nRz
sin2TR = mu^2*(1-cosIR.^2);
cosTR = sqrt(max(0,1-sin2TR));
coefR = mu*cosIR-cosTR;
rayDirX = coefR.*nRx;
rayDirY = coefR.*nRy;
rayDirZ = -mu+coefR.*nRz;
tR = (-Hscreen-hR)./rayDirZ;
xHitR = XR+tR.*rayDirX;
yHitR = YR+tR.*rayDirY;
validR = sin2TR<=1 & isfinite(tR) & tR>0 & rayDirZ<0;

% Each surface patch intercepts power L(x,y)*dx*dy from vertical rays.
% Fresnel loss, absorption, diffraction and water-surface waves neglected.
sourceR = interp2(xGrid,yGrid,Lgrid,XR,YR,'linear',0);
weightR = sourceR*dsRay^2;

% Bilinear deposition on the screen's pixel-center grid u1.
fx = (xHitR-u1(1))/du+1;
fy = (yHitR-u1(1))/du+1;
ix = floor(fx); iy = floor(fy);
keep = validR & isfinite(weightR) & weightR>=0 & ...
       ix>=1 & ix<N & iy>=1 & iy<N;
ix = ix(keep); iy = iy(keep);
ax = fx(keep)-ix; ay = fy(keep)-iy; w = weightR(keep);
ind00 = sub2ind([N,N],iy,ix);
ind10 = sub2ind([N,N],iy,ix+1);
ind01 = sub2ind([N,N],iy+1,ix);
ind11 = sub2ind([N,N],iy+1,ix+1);
energy = accumarray([ind00;ind10;ind01;ind11], ...
    [w.*(1-ax).*(1-ay);w.*ax.*(1-ay); ...
     w.*(1-ax).*ay;w.*ax.*ay], [N*N,1],@sum,0);
Iray = reshape(energy,N,N)/du^2;

% Compare SHAPE in the central well-illuminated square, not total flux.
% The surface is 96 mm wide while screen is 100 mm: edges can be dark.
roi = abs(U)<=0.45*aperture & abs(V)<=0.45*aperture;
scale = mean(C(roi))/max(mean(Iray(roi)),eps);
IrayDisplay = Iray*scale;
errRayIntensity = IrayDisplay-C;
roiRMS = sqrt(mean(errRayIntensity(roi).^2))/sqrt(mean(C(roi).^2));
fluxCaptured = sum(w)/max(sum(weightR(validR)),eps);
fprintf('  Screen illumination: %.2f%% of valid traced power deposited within pixel grid\n', ...
        100*fluxCaptured);
fprintf('  Screen intensity relative RMS (central ROI, rescaled mean): %.4g\n',roiRMS);

figure('Name','04 Predicted image by independent Snell ray tracing','Color','w');
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
cl = [min(C(:)) max(C(:))];
if cl(2)<=cl(1), cl(2)=cl(1)+eps; end
nexttile; imagesc(u1,u1,C,cl); axis image xy;
colormap(gca,gray(256)); colorbar; title('Target image');
xlabel('u (mm)'); ylabel('v (mm)');
nexttile; imagesc(u1,u1,IrayDisplay,cl); axis image xy;
colormap(gca,gray(256)); colorbar; title('Independent Snell simulation');
xlabel('u (mm)'); ylabel('v (mm)');
nexttile; imagesc(u1,u1,errRayIntensity); axis image xy; colorbar;
title('Intensity difference (simulation - target)');
xlabel('u (mm)'); ylabel('v (mm)');
sgtitle('Idealized geometric-optics screen image (contrast stretched)');

%% Export target surface for water-wave simulation

% Original optical-program units are mm.
% Convert to SI units (metres).

eta_target = double(h)*1e-3;

x = double(xs(:)')*1e-3;
y = double(ys(:)')*1e-3;

% Remove physically irrelevant mean height.
eta_target = eta_target - mean(eta_target(:));

save('target_surface.mat', ...
     'eta_target','x','y');

fprintf('Target surface exported.\n');

%% -------------------- Local functions ----------------------------------

function [C,info] = buildTargetField(P,U,V,u1)
% Build target intensity field on the screen grid.
% Output C always has mean 1.
% For image mode with flat-outside support, C is exactly 1 outside support.
    N = size(U,1);
    info = struct();
    switch lower(P.targetMode)
        case 'rings'
            sigma = P.line_FWHM_mm/(2*sqrt(2*log(2)));
            R = hypot(U,V);
            Craw = ones(N,N);
            for kRing = 1:numel(P.ring_radii_mm)
                Craw = Craw + P.targetContrast*exp(-0.5*((R-P.ring_radii_mm(kRing))/sigma).^2);
            end
            C = Craw * (N*N/sum(Craw(:)));
            info.mode = 'rings';
        case 'image'
            [pattern01,infoImg] = readTargetImageAsPattern(P.targetImageFile,P);
            pattern01 = resizeBilinear2D(pattern01,N,N);

            % MATLAB image rows grow downward. Physical v and imagesc(...);
            % axis xy grow upward. Flip exactly ONCE at the input interface.
            if P.targetFlipVertical
                pattern01 = flipud(pattern01);
            end
            if P.targetGridSmoothSigma_px > 0
                pattern01 = conv2(pattern01, ...
                    gaussianKernel2D(P.targetGridSmoothSigma_px),'same');
            end

            % Circular support with a smooth inward rolloff.  Outside
            % R >= radius, supportWeight is EXACTLY zero, hence C=1.
            R = hypot(U,V);
            switch lower(P.targetFlatOutsideMode)
                case 'none'
                    supportWeight = ones(N,N);
                case 'circle'
                    radius = P.targetOuterRadius_mm;
                    taper = P.targetCircleTaper_mm;
                    if radius <= 0 || taper < 0 || taper > radius
                        error('Invalid circular support radius/taper.');
                    end
                    if taper == 0
                        supportWeight = double(R < radius);
                    else
                        supportWeight = zeros(N,N);
                        supportWeight(R <= radius-taper) = 1;
                        edge = R > radius-taper & R < radius;
                        s = (radius-R(edge))/taper;
                        supportWeight(edge) = 0.5-0.5*cos(pi*s);
                    end
                otherwise
                    error('Unknown P.targetFlatOutsideMode.');
            end
            supportMask = supportWeight > 0;
            if ~any(supportMask(:))
                error('Target support is empty.');
            end

            % Weighted zero mean enforces mean(C)=1 without altering C=1
            % outside support.  No global scalar normalization is applied.
            weightedMean = sum(supportWeight(:).*pattern01(:))/sum(supportWeight(:));
            G = supportWeight.*(pattern01-weightedMean);
            scale = max(abs(G(:)));
            if scale < 100*eps
                error('Image target is nearly constant after processing.');
            end
            G = G/scale;
            C = 1 + P.targetContrast*G;
            if min(C(:)) <= 0
                error('Target C must be positive. Reduce contrast.');
            end
            if any(~supportMask(:)) && any(abs(C(~supportMask)-1) > 1e-12)
                error('Outside-circle field is not 1.');
            end
            info = infoImg;
            info.mode = 'image';
            info.supportMask = supportMask;
            info.supportFraction = mean(supportMask(:));
            if any(~supportMask(:))
                info.outsideMaxDeviation = max(abs(C(~supportMask)-1));
            else
                info.outsideMaxDeviation = NaN;
            end
        otherwise
            error('Unknown P.targetMode. Use ''rings'' or ''image''.');
    end
end

function [pattern01,info] = readTargetImageAsPattern(imageFile,P)
% Read a raster image and convert it to a smooth [0,1] pattern field.
% pattern01 = 1 means strongest desired bright feature.
% For robust and portable behavior, use raster files such as PNG/JPG/TIF/BMP.
    if ~isfile(imageFile)
        error('Target image file not found: %s',imageFile);
    end

    [~,~,ext] = fileparts(imageFile);
    ext = lower(ext);
    if any(strcmp(ext,{'.eps','.pdf','.svg'}))
        error(['Vector input %s is not handled directly in this script. ' ...
               'Please export the official artwork to a high-resolution PNG first, ' ...
               'then set P.targetImageFile to that PNG.'], ext);
    end

    [img,~,alpha] = imread(imageFile);
    img = im2double(img);

    if isempty(alpha)
        alpha = [];
    else
        alpha = im2double(alpha);
    end

    if ndims(img)==3
        gray = 0.2989*img(:,:,1) + 0.5870*img(:,:,2) + 0.1140*img(:,:,3);
        valueMap = max(img,[],3); % helps detect colored strokes on black background
    else
        gray = img;
        valueMap = img;
    end

    % Determine a foreground-strength map in [0,1].
    switch lower(P.targetForegroundPolarity)
        case 'bright'
            fg = valueMap;
        case 'dark'
            fg = 1-gray;
        case 'auto'
            if mean(gray(:)) > 0.5
                fg = 1-gray;    % dark artwork on bright background
            else
                fg = valueMap;  % bright / colored artwork on dark background
            end
        otherwise
            error('Unknown P.targetForegroundPolarity. Use ''auto'', ''dark'', or ''bright''.');
    end

    fg = fg - min(fg(:));
    if max(fg(:)) > 0
        fg = fg / max(fg(:));
    end

    % Auto-crop around the content to remove large empty borders.
    if P.targetAutoCrop
        if ~isempty(alpha)
            contentMask = alpha > 0.05;
        else
            contentMask = fg > max(0.05,0.25*max(fg(:)));
        end
        [r0,r1,c0,c1] = boundingBoxFromMask(contentMask,size(fg),P.targetCropPaddingFrac);
        fg = fg(r0:r1,c0:c1);
    end

    % Optional smoothing to avoid pixel-sharp discontinuities in the target.
    if P.targetSmoothSigma_px > 0
        fg = conv2(fg,gaussianKernel2D(P.targetSmoothSigma_px),'same');
    end

    % Resize to a square canvas while preserving aspect ratio by padding.
    fg = padToSquare(fg,0);

    % Convert to a soft binary / line-presence map.
    fg = fg - min(fg(:));
    if max(fg(:)) > 0
        fg = fg / max(fg(:));
    end
    pattern01 = max(0,min(1,(fg - P.targetThreshold)/(1 - P.targetThreshold + eps)));

    info = struct();
    info.imageFile = imageFile;
    info.originalSize = size(img);
end


function out = resizeBilinear2D(in,nrOut,ncOut)
% Toolbox-free bilinear resize for 2D arrays.
    [nr,nc] = size(in);
    if nr==nrOut && nc==ncOut
        out = in;
        return;
    end
    r = linspace(1,nr,nrOut);
    c = linspace(1,nc,ncOut);
    [Cq,Rq] = meshgrid(c,r);
    [C,R] = meshgrid(1:nc,1:nr);
    out = interp2(C,R,in,Cq,Rq,'linear',0);
end

function out = padToSquare(in,padValue)
    [nr,nc] = size(in);
    n = max(nr,nc);
    out = padValue*ones(n,n);
    r0 = floor((n-nr)/2)+1;
    c0 = floor((n-nc)/2)+1;
    out(r0:r0+nr-1,c0:c0+nc-1) = in;
end

function [r0,r1,c0,c1] = boundingBoxFromMask(mask,fullSize,padFrac)
    [rr,cc] = find(mask);
    if isempty(rr)
        r0 = 1; r1 = fullSize(1); c0 = 1; c1 = fullSize(2);
        return;
    end
    r0 = min(rr); r1 = max(rr); c0 = min(cc); c1 = max(cc);
    h = r1-r0+1; w = c1-c0+1;
    pad = ceil(padFrac*max(h,w));
    r0 = max(1,r0-pad); r1 = min(fullSize(1),r1+pad);
    c0 = max(1,c0-pad); c1 = min(fullSize(2),c1+pad);
end

function K = gaussianKernel2D(sigma)
    rad = max(1,ceil(3*sigma));
    x = -rad:rad;
    g = exp(-(x.^2)/(2*sigma^2));
    g = g/sum(g);
    K = g(:)*g(:)';
end

function [J,D,Lmap,outside] = mappingError(Xmap,Ymap,U,V,xGrid,yGrid,Lgrid,C)
    du = U(1,2)-U(1,1);
    dv = V(2,1)-V(1,1);
    % MATLAB gradient: first output differentiates columns (u), second rows (v).
    [X_u,X_v] = gradient(Xmap,du,dv);
    [Y_u,Y_v] = gradient(Ymap,du,dv);
    J = X_u.*Y_v-X_v.*Y_u;
    outside = Xmap < min(xGrid) | Xmap > max(xGrid) | ...
              Ymap < min(yGrid) | Ymap > max(yGrid);
    Lmap = interp2(xGrid,yGrid,Lgrid,Xmap,Ymap,'linear',0);
    D = Lmap.*J-C;
end

function A = makeNeumannLaplacianSymmetric(N,dx,dy)
% Symmetric graph/finite-volume Laplacian with homogeneous Neumann boundaries.
% A is negative semidefinite, symmetric, and has the constant vector as nullspace.
    ex = ones(N,1);
    Tx = spdiags([ex -2*ex ex],[-1 0 1],N,N);
    Tx(1,1) = -1; Tx(N,N) = -1;
    Ty = spdiags([ex -2*ex ex],[-1 0 1],N,N);
    Ty(1,1) = -1; Ty(N,N) = -1;
    A = kron(speye(N),Tx/dx^2)+kron(Ty/dy^2,speye(N));
end

function [h,info] = solvePoissonNeumann(rhs,A,N)
% Solve Laplacian(h)=rhs with Neumann compatibility and mean(h)=0.
% The RHS mean is removed because a Neumann Laplacian cannot invert its constant mode.
    rhs = rhs-mean(rhs(:));
    n = N*N;
    e = ones(n,1);
    K = [A, sparse(e); sparse(e'), sparse(1,1)];
    sol = K\[rhs(:);0];
    h = reshape(sol(1:n),N,N);
    h = h-mean(h(:));
    residual = A*h(:)-rhs(:);
    info.relativeResidual = norm(residual)/max(norm(rhs(:)),eps);
    info.rhsMeanBeforeProjection = mean(rhs(:));
end
