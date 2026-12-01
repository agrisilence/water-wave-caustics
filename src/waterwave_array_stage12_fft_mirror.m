%% waterwave_array_stage12.m
% Water surface spectral diagnostics | mirror continuation + optional Stage 2
% MATLAB R2019b+; base MATLAB only. Units: SI internally.
% This script DOES NOT synthesize element drives or simulate a driven tank.
% Input contract for MAT: eta_target [Ny x Nx] in meters; x [1 x Nx],
% y [1 x Ny] in meters, monotonically increasing. Row 1 = minimum y.
clear; close all; clc;

%% ===== User parameters ===================================================
P.inputMode = 'mat';                % 'demo' | 'mat'
P.inputFile = 'target_surface.mat';  % export from optical code (see instructions)
P.demoPattern = 'two';               % 'single' | 'two' | 'mixed' | 'rings'
P.N = 128;
P.roiWidth = 0.100;                 % desired image width (m)
P.roiHeight = 0.100;
P.useInputExtent = true;            % use real exported physical-surface extent
P.removeMean = true;
P.edgeTaperFraction = 0;            % LEGACY: changes the ROI itself; keep 0 in mirror mode
P.fftExtension = 'auto';             % 'auto': mirror for MAT, none for demos; or 'mirror'/'none'
P.showOriginalSpectrum = true;       % compare original ROI FFT with extended-domain FFT
P.scoreWeights = [0.45 0.35 0.20];  % height, gradient, curvature (sum = 1)
P.keepScoreFraction = 0.995;        % cumulative normalized mixed spectral score
P.maxComponents = 5000;            % adjustable hard limit, compare 1500/3000/5000
P.minRelativePairAmplitude = 0;     % minimum amplitude relative to largest pair
P.excludeNyquist = true;           % Nyquist bins are not unique traveling-wave directions
P.dispersion = 'gravity';            % use ideal gravity-only water waves
P.depth = 0.060;                    % uniform water depth (m)
P.g = 9.81; P.rho = 998; P.sigma = 0.072;  % SI; sigma in N/m
P.geometry = 'triangle';             % 'triangle' | 'square'
P.arrayInradius = 0.115;            % distance of each array side to origin (m)
P.arrayRotationDeg = 0;
P.roiOverrideForGeometry = [];       % []: use FFT sampling extent
P.tankHalfSize = [0.30 0.30];       % rectangular tank half-lengths [x y] (m)
P.packetCycles = 3;                 % preliminary required pre-arrival cycles
P.startMargin = 0.10;               % time margin, seconds
P.plotTopModes = 25;
P.spectralDiagnostics = true; % compare seam jump + axial power before/after extension
P.fftOnly = true;                 % focus on FFT analysis; skips array planning
P.saveOutput = true;
P.outputFile = 'stage12_fft_results.mat';

%% ===== Stage 1: import / preprocess ====================================
if strcmpi(P.inputMode,'demo')
    Nx=P.N; Ny=P.N;
    x=(-Nx/2:Nx/2-1)*(P.roiWidth/Nx);
    y=(-Ny/2:Ny/2-1)*(P.roiHeight/Ny);
    [X,Y]=meshgrid(x,y);
    switch lower(P.demoPattern)
        case 'single'
            eta_target=0.18e-3*cos(2*pi*(4*X/P.roiWidth+2*Y/P.roiHeight)+0.35);
        case 'two'
            eta_target=0.16e-3*cos(2*pi*4*X/P.roiWidth+0.25) ...
                      +0.12e-3*cos(2*pi*3*Y/P.roiHeight-0.70);
        case 'mixed'
            eta_target=0.14e-3*cos(2*pi*(3*X/P.roiWidth+Y/P.roiHeight)+.2) ...
                      +0.08e-3*cos(2*pi*(6*X/P.roiWidth-4*Y/P.roiHeight)-.8) ...
                      +0.05e-3*cos(2*pi*7*Y/P.roiHeight+1.1);
        case 'rings'
            R=hypot(X,Y);
            eta_target=0.16e-3*exp(-((R-0.023)/0.005).^2) ...
                      -0.10e-3*exp(-((R-0.037)/0.004).^2);
        otherwise
            error('Unknown P.demoPattern');
    end
elseif strcmpi(P.inputMode,'mat')
    S=load(P.inputFile);
    assert(isfield(S,'eta_target') && isfield(S,'x') && isfield(S,'y'), ...
        'MAT file must contain eta_target (m), x (m), y (m).');
    eta_target=double(S.eta_target); x=double(S.x(:)'); y=double(S.y(:)');
    [Ny,Nx]=size(eta_target);
    assert(numel(x)==Nx && numel(y)==Ny,'Dimensions of eta_target and x,y disagree');
else
    error('P.inputMode must be demo or mat');
end
[Ny,Nx]=size(eta_target);
assert(Ny>=8 && Nx>=8 && mod(Nx,2)==0 && mod(Ny,2)==0, ...
    'Both dimensions must be even and at least 8');
assert(all(isfinite(eta_target(:))) && all(diff(x)>0) && all(diff(y)>0), ...
    'Invalid/non-finite target or non-increasing coordinates');
dx=mean(diff(x)); dy=mean(diff(y));
assert(max(abs(diff(x)-dx))<1e-5*dx && max(abs(diff(y)-dy))<1e-5*dy, ...
    'FFT requires uniform grid. Resample first.');
Lx=Nx*dx; Ly=Ny*dy;
[X,Y]=meshgrid(x,y);
eta_raw=eta_target;
eta=eta_raw;
if strcmpi(P.fftExtension,'auto')
    if strcmpi(P.inputMode,'mat'), P.fftExtension='mirror';
    else, P.fftExtension='none'; end
end
if P.removeMean, eta=eta-mean(eta(:)); end
if strcmpi(P.fftExtension,'mirror') && P.edgeTaperFraction>0
    warning('Mirror extension is intended to preserve the target: set edgeTaperFraction=0.');
end
if P.edgeTaperFraction>0
    wx=taper1D(Nx,P.edgeTaperFraction); wy=taper1D(Ny,P.edgeTaperFraction);
    eta=eta.*(wy(:)*wx(:)');
    eta=eta-mean(eta(:));
end
preprocessRMS=norm(eta(:)-eta_raw(:))/max(norm(eta_raw(:)),eps);

% The given optical surface is NOT periodic. Periodic FFT of the raw ROI
% can create large seam jumps. Mirror continuation preserves every ROI
% sample and joins both opposing edges continuously, without tapering or
% flattening the actual target. It does not guarantee derivative continuity.
origNx=Nx; origNy=Ny; xROI=x; yROI=y; XROI=X; YROI=Y;
etaOriginalFFT=fft2(eta);
if P.spectralDiagnostics
    seamDiagnostics(eta,dx,dy,'Original ROI');
end
switch lower(P.fftExtension)
    case 'mirror'
        etaFFT=[eta,fliplr(eta);flipud(eta),rot90(eta,2)];
        xFFT=x(1)+(0:2*Nx-1)*dx;
        yFFT=y(1)+(0:2*Ny-1)*dy;
    case 'none'
        etaFFT=eta; xFFT=x; yFFT=y;
    otherwise
        error('P.fftExtension must be mirror or none');
end
[Ny,Nx]=size(etaFFT);
Lx=Nx*dx; Ly=Ny*dy;
if P.spectralDiagnostics
    seamDiagnostics(etaFFT,dx,dy,['FFT domain (',P.fftExtension,')']);
end
% FFT normalization on the CONTINUED domain: etaFFT=real(ifft2(F)).
F=fft2(etaFFT);
kxv=(2*pi/Lx)*[0:(Nx/2-1),-Nx/2:-1];
kyv=(2*pi/Ly)*[0:(Ny/2-1),-Ny/2:-1];
assert(all(diff(fftshift(kxv))>0) && all(diff(fftshift(kyv))>0), ...
    'FFT wavenumber axes must increase after fftshift.');
[KX,KY]=meshgrid(kxv,kyv);
K=hypot(KX,KY);

% Construct canonical Hermitian pairs. Include Nyquist self-conjugate bins.
idx1=[]; idx2=[];
for j=1:Nx
    j2=mod(-(j-1),Nx)+1;
    for i=1:Ny
        i2=mod(-(i-1),Ny)+1;
        a=sub2ind([Ny,Nx],i,j); b=sub2ind([Ny,Nx],i2,j2);
        if a<=b && a~=1
            idx1(end+1,1)=a; %#ok<AGROW>
            idx2(end+1,1)=b; %#ok<AGROW>
        end
    end
end
kpair=K(idx1);
coeff=F(idx1)/(Nx*Ny);
isSelf=idx1==idx2;
pairAmp=2*abs(coeff); pairAmp(isSelf)=abs(coeff(isSelf));
mult=2*ones(size(idx1)); mult(isSelf)=1;
powerPair=mult.*abs(F(idx1)).^2/(Nx*Ny)^2;
weights=P.scoreWeights(:)';
assert(all(weights>=0) && any(weights>0),'Invalid score weights');
weights=weights/sum(weights);
E0=sum(powerPair); E1=sum(powerPair.*kpair.^2); E2=sum(powerPair.*kpair.^4);
score=weights(1)*powerPair/max(E0,eps)+ ...
      weights(2)*powerPair.*kpair.^2/max(E1,eps)+ ...
      weights(3)*powerPair.*kpair.^4/max(E2,eps);
[~,ord]=sort(score,'descend');
if P.excludeNyquist
    invalid=(abs(KX(idx1))>=pi/dx-1e-9) | (abs(KY(idx1))>=pi/dy-1e-9);
    if any(invalid & powerPair>0)
        fprintf('Nyquist bins excluded: %.3g%% of height spectral power.\n', ...
            100*sum(powerPair(invalid))/max(E0,eps));
    end
    ord=ord(~invalid(ord));
end
ord=ord(pairAmp(ord)>=max(pairAmp)*P.minRelativePairAmplitude);
cum=cumsum(score(ord))/max(sum(score),eps);
nNeeded=find(cum>=P.keepScoreFraction,1,'first');
if isempty(nNeeded), nNeeded=numel(ord); end
nKeep=min([nNeeded,P.maxComponents,numel(ord)]);
selected=ord(1:nKeep);
retainedScore=sum(score(selected))/max(sum(score),eps);
Fkeep=zeros(Ny,Nx);
Fkeep(idx1(selected))=F(idx1(selected));
Fkeep(idx2(selected))=F(idx2(selected));
% Preserve full Fourier reality: exact conjugates in the kept pair.
Fkeep(idx2(selected))=conj(Fkeep(idx1(selected)));
Fkeep(1,1)=0;
etaKeepFull=real(ifft2(Fkeep));
eta_keep=etaKeepFull(1:origNy,1:origNx); % ONLY original physical ROI

% Report errors on actual requested optical ROI, not on mirrored padding.
heightRel=norm(eta_keep(:)-eta(:))/max(norm(eta(:)),eps);
[gradRel,curvRel]=roiDerivativeErrors(eta,eta_keep,dx,dy);
[gradRelFull,curvRelFull]=spectralErrors(F,Fkeep,K,Nx*Ny);
if isempty(selected), error('No Fourier components retained'); end
kS=kpair(selected); ampS=pairAmp(selected); phaseS=angle(coeff(selected));
kxS=KX(idx1(selected)); kyS=KY(idx1(selected));
lambdaS=2*pi./kS;

fprintf('\nSTAGE 1 | spectral analysis\n');
fprintf('Source: %s | original ROI %d x %d | FFT %d x %d (%s extension)\n', ...
    P.inputMode,origNx,origNy,Nx,Ny,P.fftExtension);
fprintf('Grid dx/dy = %.3f / %.3f mm\n',dx*1e3,dy*1e3);
fprintf('Preprocessing relative RMS change (vs original): %.4g\n',preprocessRMS);
fprintf('Retained independent components: %d / %d (%.3f%% of weighted score)\n', ...
    nKeep,numel(idx1),100*retainedScore);
fprintf('k range %.4g .. %.4g rad/m | lambda %.3g .. %.3g mm\n', ...
    min(kS),max(kS),min(lambdaS)*1e3,max(lambdaS)*1e3);
fprintf('Original ROI reconstruction errors: height %.4g, gradient %.4g, curvature %.4g (relative RMS)\n', ...
    heightRel,gradRel,curvRel);
fprintf('Continued-domain spectral derivative errors: gradient %.4g, curvature %.4g\n', ...
    gradRelFull,curvRelFull);
if nKeep>=P.maxComponents
    fprintf('NOTICE: P.maxComponents=%d limit reached; weighted-score target was not necessarily met.\n',P.maxComponents);
end
fprintf('Nyquist wavelengths: x %.3g mm, y %.3g mm\n',2*dx*1e3,2*dy*1e3);

% Reconstruction accuracy versus retained-mode count (same score ordering).
trialCounts=unique([min(500,nKeep),min(1500,nKeep),min(3000,nKeep),nKeep]);
trialErrors=zeros(numel(trialCounts),3);
for jTrial=1:numel(trialCounts)
    ids=ord(1:trialCounts(jTrial));
    Ftrial=zeros(Ny,Nx);
    Ftrial(idx1(ids))=F(idx1(ids));
    Ftrial(idx2(ids))=conj(Ftrial(idx1(ids)));
    rec=real(ifft2(Ftrial));
    rec=rec(1:origNy,1:origNx);
    trialErrors(jTrial,1)=norm(rec(:)-eta(:))/max(norm(eta(:)),eps);
    [trialErrors(jTrial,2),trialErrors(jTrial,3)]=roiDerivativeErrors(eta,rec,dx,dy);
end
fprintf('ROI convergence vs number of independent Fourier modes:\n');
fprintf('  modes        height RMS      gradient RMS     curvature RMS\n');
for jTrial=1:numel(trialCounts)
    fprintf('  %5d        %9.4g       %9.4g       %9.4g\n', ...
        trialCounts(jTrial),trialErrors(jTrial,:));
end

figure('Name','Figure 1 - target preprocessing','Color','w');
tiledlayout(1,3,'Padding','compact');
nexttile; imagesc(x*1e3,y*1e3,eta_raw*1e3); axis image xy; colorbar;
title('Input height (mm)'); xlabel('x (mm)'); ylabel('y (mm)');
nexttile; surf(X*1e3,Y*1e3,eta*1e3,'EdgeColor','none'); view(40,35);
title('Preprocessed target (mm)'); xlabel('x (mm)'); ylabel('y (mm)'); zlabel('\eta (mm)');
nexttile; imagesc(x*1e3,y*1e3,eta_keep*1e3); axis image xy; colorbar;
title(sprintf('Retained modes (%d)',nKeep)); xlabel('x (mm)'); ylabel('y (mm)');

figure('Name','Figure 2 - continued-domain complex spectrum','Color','w');
tiledlayout(1,3,'Padding','compact');
% fftshift applies identically to axes and data. The axes must be increasing.
kxPlot=fftshift(kxv);
kyPlot=fftshift(kyv);
Fmag=fftshift(abs(F)/(Nx*Ny));
Fphase=fftshift(angle(F));
keepMask=fftshift(abs(Fkeep)) > max(abs(Fkeep(:)))*1e-12;
% FFT phase is undefined for vanishing coefficients; hide numerical noise.
phaseThreshold=max(Fmag(:))*1e-8;
validPhase=Fmag>phaseThreshold;

nexttile;
imagesc(kxPlot,kyPlot,log10(Fmag+1e-12));
axis image xy; colorbar;
title(sprintf('log_{10}|FFT| (m) - %s',P.fftExtension)); xlabel('k_x (rad/m)'); ylabel('k_y (rad/m)');

nexttile;
hPhase=imagesc(kxPlot,kyPlot,Fphase);
set(hPhase,'AlphaData',double(validPhase));
set(gca,'Color',[0.90 0.90 0.90]);
axis image xy; colorbar; caxis([-pi pi]);
title('FFT phase (rad, significant bins only)'); xlabel('k_x (rad/m)'); ylabel('k_y (rad/m)');

nexttile;
imagesc(kxPlot,kyPlot,double(keepMask));
axis image xy; colorbar; caxis([0 1]);
title('Retained conjugate bins'); xlabel('k_x (rad/m)'); ylabel('k_y (rad/m)');

if P.showOriginalSpectrum && strcmpi(P.fftExtension,'mirror')
    figure('Name','Original vs continued spectrum','Color','w');
    tiledlayout(1,2,'Padding','compact');
    kxOrig=fftshift((2*pi/(origNx*dx))*[0:origNx/2-1,-origNx/2:-1]);
    kyOrig=fftshift((2*pi/(origNy*dy))*[0:origNy/2-1,-origNy/2:-1]);
    originalMag=fftshift(abs(etaOriginalFFT)/(origNx*origNy));
    nexttile; imagesc(kxOrig,kyOrig,log10(originalMag+1e-12));
    axis image xy; colorbar; title('Original ROI: periodic FFT');
    xlabel('k_x (rad/m)'); ylabel('k_y (rad/m)');
    nexttile; imagesc(kxPlot,kyPlot,log10(Fmag+1e-12));
    axis image xy; colorbar; title('Mirrored continuation FFT');
    xlabel('k_x (rad/m)'); ylabel('k_y (rad/m)');
end


if P.fftOnly
    figure('Name','FFT reconstruction convergence','Color','w');
    semilogy(trialCounts,trialErrors,'o-','LineWidth',1.2);
    xlabel('Number of retained independent Fourier components');
    ylabel('Relative RMS error on original ROI');
    legend('Height','Gradient','Laplacian curvature','Location','best');grid on;
    R=struct();
    R.P=P;R.x=x;R.y=y;R.eta_raw=eta_raw;R.eta=eta;R.eta_keep=eta_keep;
    R.xFFT=xFFT;R.yFFT=yFFT;R.etaFFT=etaFFT;R.etaKeepFull=etaKeepFull;
    R.F=F;R.Fkeep=Fkeep;R.kxv=kxv;R.kyv=kyv;
    R.selected=selected;R.linearIndex=idx1(selected);R.partnerIndex=idx2(selected);
    R.kx=kxS;R.ky=kyS;R.k=kS;R.waveAmplitude=ampS;R.phase=phaseS;
    R.heightRel=heightRel;R.gradientRel=gradRel;R.curvatureRel=curvRel;
    R.gradientRelFull=gradRelFull;R.curvatureRelFull=curvRelFull;
    R.trialCounts=trialCounts;R.trialErrors=trialErrors;
    if P.saveOutput
        save(P.outputFile,'R','-v7');
        fprintf('Saved FFT-only results to %s\n',P.outputFile);
    end
    return;
end

%% ===== Stage 2: dispersion and first-arrival geometry ===================
[omega,cp,cg,capRatio]=dispersion(kS,P);
frequency=omega/(2*pi); period=2*pi./omega;
fprintf('\nSTAGE 2 | ideal %s dispersion, depth %.1f mm\n',P.dispersion,1e3*P.depth);
fprintf('Frequency %.3g .. %.3g Hz | period %.3g .. %.3g s\n', ...
    min(frequency),max(frequency),min(period),max(period));
fprintf('Phase speed %.4g .. %.4g m/s | group speed %.4g .. %.4g m/s\n', ...
    min(cp),max(cp),min(cg),max(cg));
if strcmpi(P.dispersion,'gravity')
    fprintf('Surface tension deliberately excluded (ideal gravity-wave model).\n');
end

% Ray tracing here is ONLY a geometric planning estimate, NOT wave diffraction.
polygon=arrayPolygon(P.geometry,P.arrayInradius,P.arrayRotationDeg);
if isempty(P.roiOverrideForGeometry)
    roiHalf=[(max(x)-min(x))/2,(max(y)-min(y))/2];
else
    roiHalf=P.roiOverrideForGeometry/2;
end
roiCenter=[(max(x)+min(x))/2,(max(y)+min(y))/2];
roiCorners=roiCenter+[-roiHalf(1),-roiHalf(2);roiHalf(1),-roiHalf(2); ...
    roiHalf(1),roiHalf(2);-roiHalf(1),roiHalf(2);0,0];
assert(all(inpolygon(roiCorners(:,1),roiCorners(:,2),polygon(:,1),polygon(:,2))), ...
    'Array polygon must enclose the whole target region; increase inradius.');
assert(all(abs(polygon(:,1))<P.tankHalfSize(1)) && ...
       all(abs(polygon(:,2))<P.tankHalfSize(2)), ...
       'Array polygon must fit inside the rectangular tank.');

chosenK=[kxS(:),kyS(:)]; chosenPhase=phaseS(:); sideIndex=zeros(nKeep,1);
travelMin=nan(nKeep,1); travelMax=nan(nKeep,1);
sideRange=nan(nKeep,2); coverage=zeros(nKeep,1);
for n=1:nKeep
    v=chosenK(n,:)/kS(n);
    option(1)=rayBundle(roiCorners,v,polygon); %#ok<SAGROW>
    option(2)=rayBundle(roiCorners,-v,polygon);
    % Prefer all five back-traced rays reaching same side; then shortest path.
    quality=[option.coverage] - 1e-3*[option.meanDistance];
    [~,id]=max(quality);
    if id==2
        chosenK(n,:)=-chosenK(n,:);
        chosenPhase(n)=-chosenPhase(n); % cos(k.r+phi)=cos(-k.r-phi)
    end
    sideIndex(n)=option(id).side;
    travelMin(n)=option(id).minDistance;
    travelMax(n)=option(id).maxDistance;
    sideRange(n,:)=option(id).alongRange;
    coverage(n)=option(id).coverage;
end
if any(coverage<1)
    warning('%d modes have incomplete same-side corner coverage. Stage 3 needs multi-side/finite-aperture design.',sum(coverage<1));
end
travelFast=travelMin./cg;
travelSlow=travelMax./cg;
% For a finite-duration sinusoidal burst of Ncycles, schedule first arrival
% Ncycles * T before focus; start times are preliminary, not drive solutions.
requiredLead=travelSlow+P.packetCycles.*period;
tTarget=max(requiredLead)+P.startMargin;
tStart=tTarget-requiredLead;
% Conservative early-return surrogate: source-to-wall shortest gap, then
% wall-to-ROI minimum Euclidean distance, both divided by cg. Not an
% accurate specular reflection path; Stage 5 must compute actual reflections.
wallGap=min(P.tankHalfSize-[max(abs(polygon(:,1))),max(abs(polygon(:,2)))]);
reflectLeadLower=2*wallGap./cg;
reflectTimeEstimate=tStart+travelFast+reflectLeadLower;
fprintf('Estimated direct arrival window %.3f .. %.3f s AFTER start (mode-dependent)\n', ...
    min(travelFast),max(travelSlow));
fprintf('Provisional target time %.3f s | starts %.3f .. %.3f s\n', ...
    tTarget,min(tStart),max(tStart));
fprintf('Geometric crude reflected-arrival proxy %.3f .. %.3f s (absolute)\n', ...
    min(reflectTimeEstimate),max(reflectTimeEstimate));
fprintf('Single-side coverage for all 5 ROI samples: %.1f%% of retained modes\n', ...
    100*mean(coverage==1));
fprintf('Max k*A for retained height amplitudes %.4g (small-steepness indicator)\n', ...
    max(kS.*ampS));
fprintf('NOTE: No array-element drive/transfer function or full-tank wave field is computed yet.\n');

%% ===== Figures (1 to 4; Fig 4 is geometry planning only) ================
kk=linspace(max(1e-3,min(kS)*0.8),max(kS)*1.15,400);
[ww,cpp,cgg,rr]=dispersion(kk,P);
figure('Name','Figure 3 - dispersion','Color','w');
tiledlayout(2,2,'Padding','compact');
nexttile; plot(kk,ww/(2*pi)); xlabel('k (rad/m)');ylabel('f (Hz)');grid on;
nexttile; plot(kk,cpp,kk,cgg); legend('c_p','c_g');xlabel('k (rad/m)');ylabel('speed (m/s)');grid on;
nexttile; plot(kk,2*pi./kk*1e3);xlabel('k (rad/m)');ylabel('\lambda (mm)');grid on;
nexttile; plot(kk,rr);xlabel('k (rad/m)');ylabel('capillary / gravity');grid on;

% Figure 4 geometry is controlled only by P.geometry, P.arrayInradius,
% P.arrayRotationDeg, P.tankHalfSize and the ROI, NOT by the k range.
% Time estimates above are planning proxies; do not interpret this as an
% automatically optimized array or a verified reflection-free layout.
figure('Name','Figure 4 - array and selected k directions','Color','w');
tiledlayout(1,2,'Padding','compact');
nexttile; hold on; axis equal; box on; grid on;
polyClosed=[polygon;polygon(1,:)]; plot(polyClosed(:,1)*1e3,polyClosed(:,2)*1e3,'k-','LineWidth',1.5);
rectangle('Position',[-P.tankHalfSize(1),-P.tankHalfSize(2), ...
    2*P.tankHalfSize(1),2*P.tankHalfSize(2)]*1e3,'LineStyle','--');
rectangle('Position',[(roiCenter-roiHalf),2*roiHalf]*1e3,'EdgeColor','b');
for side=1:size(polygon,1)
    mid=(polygon(side,:)+polygon(mod(side,size(polygon,1))+1,:))/2;
    text(mid(1)*1e3,mid(2)*1e3,sprintf('Side %d',side));
end
xlabel('x (mm)');ylabel('y (mm)');title('Tank, array, imaging ROI');
nexttile; hold on; axis equal; box on; grid on;
[~,strong]=sort(ampS,'descend');
strong=strong(1:min(P.plotTopModes,numel(strong)));
quiver(zeros(numel(strong),1),zeros(numel(strong),1), ...
    chosenK(strong,1)./kS(strong),chosenK(strong,2)./kS(strong),0);
xlim([-1.2,1.2]);ylim([-1.2,1.2]);
xlabel('k_x/k');ylabel('k_y/k');title('Directions of strongest retained modes');

%% ===== Save as interface to Stage 3 ====================================
R=struct();
R.P=P; R.x=x;R.y=y; R.eta_raw=eta_raw; R.eta=eta;R.eta_keep=eta_keep;
R.xFFT=xFFT;R.yFFT=yFFT;R.etaFFT=etaFFT;R.etaKeepFull=etaKeepFull;
R.originalFFT=etaOriginalFFT;R.originalSize=[origNy,origNx];
R.F=F; R.Fkeep=Fkeep; R.kxv=kxv;R.kyv=kyv;
R.selected=selected;R.linearIndex=idx1(selected);R.partnerIndex=idx2(selected);
R.kx=kxS;R.ky=kyS;R.k=kS;R.waveAmplitude=ampS;R.phase=phaseS;
R.omega=omega;R.frequency=frequency;R.cp=cp;R.cg=cg;R.period=period;
R.capRatio=capRatio;R.polygon=polygon;R.chosenK=chosenK;
R.chosenPhase=chosenPhase;R.sideIndex=sideIndex;R.sideRange=sideRange;R.coverage=coverage;
R.travelMin=travelMin;R.travelMax=travelMax;R.tStart=tStart;R.tTarget=tTarget;
R.heightRel=heightRel;R.gradientRel=gradRel;R.curvatureRel=curvRel;
R.gradientRelFull=gradRelFull;R.curvatureRelFull=curvRelFull;
R.trialCounts=trialCounts;R.trialErrors=trialErrors;
if P.saveOutput
    save(P.outputFile,'R','-v7');
    fprintf('Saved Stage 1-2 results to %s\n',P.outputFile);
end

%% ===== Local functions ==================================================
function seamDiagnostics(a,dx,dy,label)
    rx=a(:,1)-a(:,end); ry=a(1,:)-a(end,:);
    stepx=diff(a,1,2);stepy=diff(a,1,1);
    rms1=@(q) sqrt(mean(q(:).^2));
    seamX=rms1(rx)/max(rms1(stepx),eps);
    seamY=rms1(ry)/max(rms1(stepy),eps);
    F0=fft2(a);pow=abs(F0).^2;pow(1,1)=0;
    total=sum(pow(:));
    fprintf('FFT seam diagnostics [%s]: x=%.3g, y=%.3g (relative to adjacent increments)\n',...
       label,seamX,seamY);
    fprintf('FFT axes power [%s]: kx=0 %.2f%%, ky=0 %.2f%%, union %.2f%%\n',...
       label,100*sum(pow(:,1))/max(total,eps),...
       100*sum(pow(1,:))/max(total,eps),...
       100*(sum(pow(:,1))+sum(pow(1,:)))/max(total,eps));
end

function [gradRel,curvRel]=roiDerivativeErrors(eta,rec,dx,dy)
    % Physical-space finite differences on original ROI, not on padding.
    [ax,ay]=gradient(eta,dx,dy);
    [bx,by]=gradient(rec,dx,dy);
    gradRel=sqrt(sum((bx(:)-ax(:)).^2+(by(:)-ay(:)).^2) / ...
       max(sum(ax(:).^2+ay(:).^2),eps));
    [axx,~]=gradient(ax,dx,dy);[~,ayy]=gradient(ay,dx,dy);
    [bxx,~]=gradient(bx,dx,dy);[~,byy]=gradient(by,dx,dy);
    lapA=axx+ayy;lapB=bxx+byy;
    curvRel=norm(lapB(:)-lapA(:))/max(norm(lapA(:)),eps);
end

function w=taper1D(N,f)
    assert(f>=0 && f<0.5,'edgeTaperFraction must be in [0,0.5)');
    w=ones(1,N); m=round(f*N);
    if m>=2
        t=(0:m-1)/(m-1);
        ramp=0.5*(1-cos(pi*t));
        w(1:m)=ramp;w(end-m+1:end)=fliplr(ramp);
    end
end

function [gErr,cErr]=spectralErrors(F,G,K,~)
    gErr=sqrt(sum(abs(F(:)-G(:)).^2.*K(:).^2)/max(sum(abs(F(:)).^2.*K(:).^2),eps));
    cErr=sqrt(sum(abs(F(:)-G(:)).^2.*K(:).^4)/max(sum(abs(F(:)).^2.*K(:).^4),eps));
end

function [w,cp,cg,ratio]=dispersion(k,P)
    k=double(k); ratio=(P.sigma/(P.rho*P.g))*k.^2;
    if strcmpi(P.dispersion,'gravity')
        a=0;
    elseif strcmpi(P.dispersion,'gravity-capillary')
        a=P.sigma/P.rho;
    else
        error('Dispersion must be gravity or gravity-capillary');
    end
    F=P.g*k+a*k.^3; th=tanh(k*P.depth);
    w=sqrt(F.*th); cp=w./k;
    sech2=1-th.^2;
    cg=((P.g+3*a*k.^2).*th+F.*P.depth.*sech2)./(2*w);
end

function poly=arrayPolygon(kind,r,rotationDegrees)
    switch lower(kind)
        case 'triangle'
            sides=3;
            theta=pi/2+(0:sides-1)*2*pi/sides;
            radius=2*r;
        case 'square'
            sides=4;
            theta=pi/4+(0:sides-1)*2*pi/sides;
            radius=r*sqrt(2);
        otherwise
            error('P.geometry must be triangle or square');
    end
    theta=theta+rotationDegrees*pi/180;
    poly=radius*[cos(theta(:)),sin(theta(:))];
end

function o=rayBundle(roiPoints,d,poly)
% Trace backwards from five ROI samples to first side intersection.
    nSides=size(poly,1);nPts=size(roiPoints,1);
    allS=nan(nPts,1);side=zeros(nPts,1);along=nan(nPts,1);
    for v=1:nPts
        q=roiPoints(v,:);bestS=Inf;
        for a=1:nSides
            p0=poly(a,:);p1=poly(mod(a,nSides)+1,:);e=p1-p0;
            % q - s*d = p0 + tau*e; solve [d e]*[s;tau]=q-p0.
            M=[d(:),e(:)];
            if abs(det(M))<1e-12,continue;end
            result=M\(q-p0)';s=result(1);tau=result(2);
            if s>1e-10 && tau>=-1e-9 && tau<=1+1e-9 && s<bestS
                bestS=s;side(v)=a;along(v)=tau;end
        end
        if isfinite(bestS),allS(v)=bestS;end
    end
    main=mode(side(side>0));
    if isempty(main),main=0;end
    ok=side==main & main>0;
    o.side=main;o.coverage=sum(ok)/nPts;
    if any(ok)
        o.minDistance=min(allS(ok));o.maxDistance=max(allS(ok));
        o.meanDistance=mean(allS(ok));
        o.alongRange=[min(along(ok)),max(along(ok))];
    else
        o.minDistance=nan;o.maxDistance=nan;o.meanDistance=Inf;
        o.alongRange=[nan nan];
    end
end
