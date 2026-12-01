function out=waterwave_array_stage34_case(stage34Override)
%% WATER-WAVE PERIPHERAL ARRAY | Stage 3–4
% Linear, inviscid, gravity-wave proof-of-concept. Base MATLAB R2019b+.
% Input from waterwave_array_stage12_fft_mirror.m with P.fftOnly=true:
%     stage12_fft_results.mat containing struct R.
% Stage 3: explicit finite-width boundary elements + time-domain q_j(t).
% Stage 4: independent outgoing cylindrical-wave array propagation from
%          q_j(t), never direct target Fourier synthesis.
%
% IMPORTANT MODEL LIMITATION: This is a 2-D outgoing-wave / dipole Green
% surrogate with finite-depth piston transfer. It is NOT a full linear
% potential-flow boundary-value solver. The smooth envelope is transported
% at group velocity (narrow-band approximation); its Fourier sidebands are
% not individually dispersed. Reflections are omitted. Use the single-wave
% tests and mesh/bandwidth convergence checks before physical conclusions.
if nargin<1,stage34Override=struct();end
assert(isstruct(stage34Override),'Override must be a struct');

%% ---------------- USER PARAMETERS --------------------------------------
P.inputMode='demo';           % 'demo' first; 'fft' to use Stage 1 output
P.inputFile='stage12_fft_results.mat';
P.demo='single';                 % 'single' | 'two' | 'mixed'
P.geometry='triangle';           % 'triangle' | 'square'
P.arrayInradius=0.115;          % m; preserve previous Stage 1–2 geometry
P.arrayRotationDeg=0;
P.tankHalfSize=[0.30,0.30];    % m; only plotted, NO reflection model
P.waterDepth=0.060; P.g=9.81;
P.lengthScale=1;               % SIMILARITY scale: multiply all lengths
P.maxModes=12;                 % START SMALL. High mode count expensive!
P.modeSelection='amplitude';    % 'amplitude' | 'retained_order'
P.elementsPerSide=36;
P.elementWidthFraction=0.85;  % relative to cell pitch; <=1
P.apertureGuard=0.025;         % m additional lateral extent on assigned edge
P.minActiveElements=6;
P.riseCycles=2;               % smooth ramp in units of each mode period
P.holdExtraCycles=2;
P.startMargin=0.12;            % seconds
P.regularization=1e-7;
P.driveStrategy='independent';   % 'uniform' or 'independent'
P.driveRidge=1e-3;               % independent-drive regularization        % scalar complex-mode calibration ridge
P.tankGridN=85;               % full-tank visualization resolution
P.frameCount=36;              % snapshots over 0..t_target + hold
P.extraTimeAfterFocus=0.25;   % s
P.saveAnimation=false;         % true -> animated GIF (slow)
P.animationFile='waterwave_stage34.gif';
% New: animated piston-board visualization (does not change the solver)
P.showPistonAnimation=true;       % show synchronized wave + moving boards
P.savePistonAnimation=false;      % true -> save separate GIF
P.pistonAnimationFile='piston_array_motion.gif';
P.pistonFrameCount=120;      % use more frames for piston animation
P.pistonMagnification=200;        % VISUAL only: physical board displacement x 200
P.pistonSide='auto';              % 'auto' chooses the side with largest RMS drive
P.pistonTimeView='focus';         % 'focus' = oscillations near target; 'full' = entire start-to-focus interval
P.pistonCyclesToShow=4;          % approximate cycles of strongest drive component
P.pistonBoardThickness_mm=2.5;  % VISUAL board thickness in mm (not physical thickness)
P.pistonShowTrace=true;          % plot actual board-center displacement as a thick line
P.pistonPlaybackPause=0.025;      % seconds per drawn frame (preview only)
P.showDriveSignals=true;
P.plotModes=8;
P.outputFile='stage34_results.mat';
P.showStagePlots=true;
% Apply named override parameters to this isolated scenario.
fn=fieldnames(stage34Override);
for jf=1:numel(fn)
    if ~isfield(P,fn{jf}),error('Unknown Stage 3-4 parameter: %s',fn{jf});end
    P.(fn{jf})=stage34Override.(fn{jf});
end

%% ---------------- LOAD FFT TARGET -------------------------------------
if strcmpi(P.inputMode,'fft')
    assert(isfile(P.inputFile),'Missing Stage 1 output: %s',P.inputFile);
    S=load(P.inputFile,'R');
    assert(isfield(S,'R'),'MAT file must contain R');
    R=S.R;
    assert(all(isfield(R,{'x','y','eta','kx','ky','waveAmplitude','phase'})), ...
        'R is missing FFT-only fields. Re-run Stage 1 with P.fftOnly=true.');
    fprintf('Using Stage 1–2 FFT output: %s\n',P.inputFile);
elseif strcmpi(P.inputMode,'demo')
    R=makeDemo(P.demo);
    fprintf('Running built-in %s demo.\n',P.demo);
else
    error('P.inputMode must be demo or fft');
end
x=R.x(:)'*P.lengthScale; y=R.y(:)'*P.lengthScale;
etaFull=R.eta*P.lengthScale;
assert(size(etaFull,1)==numel(y) && size(etaFull,2)==numel(x));
[XX,YY]=meshgrid(x,y);
assert(all(diff(x)>0) && all(diff(y)>0));
allKx=R.kx(:)/P.lengthScale; allKy=R.ky(:)/P.lengthScale;
allAmp=R.waveAmplitude(:)*P.lengthScale;
allPhase=R.phase(:);
% fft2 uses its FIRST ARRAY SAMPLE as the spatial origin. Correct the
% coefficient phase before using physical x,y coordinates in exp(i*k.r).
% Demo data already uses physical phases and needs no correction.
if strcmpi(P.inputMode,'fft')
    if isfield(R,'xFFT') && isfield(R,'yFFT')
        allPhase=allPhase-allKx(:)*(R.xFFT(1)*P.lengthScale) ...
                         -allKy(:)*(R.yFFT(1)*P.lengthScale);
    else
        error('FFT data lacks xFFT/yFFT required for physical phase origin.');
    end
end
assert(numel(allKx)==numel(allAmp) && all(allAmp>=0));
% Select only N dominant independent Hermitian PAIRS for the first physical test.
if strcmpi(P.modeSelection,'amplitude')
    [~,order]=sort(allAmp,'descend');
else
    order=(1:numel(allAmp))';
end
nm=min(P.maxModes,numel(order)); assert(nm>=1);
ids=order(1:nm);
kx=allKx(ids);ky=allKy(ids); amp=allAmp(ids);phase=allPhase(ids);
k=hypot(kx,ky);
assert(all(k>0),'Only nonzero traveling-wave components supported');
% Pure gravity, finite-depth dispersion. No capillary terms.
[w,cg,cp]=gravityDispersion(k,P.waterDepth*P.lengthScale,P.g);
T=2*pi./w;

% Ideal kept-mode reference, NOT a forward propagation simulation.
etaReference=zeros(size(XX));
for m=1:nm
    etaReference=etaReference+amp(m)*cos(kx(m)*XX+ky(m)*YY+phase(m));
end
baselineError=relRMS(etaReference,etaFull);

%% ---------------- STAGE 3: ELEMENTS AND DRIVES -------------------------
poly=arrayPolygon(P.geometry,P.arrayInradius*P.lengthScale,P.arrayRotationDeg);
assert(all(abs(poly(:,1))<P.tankHalfSize(1)*P.lengthScale) && ...
       all(abs(poly(:,2))<P.tankHalfSize(2)*P.lengthScale), ...
       'Array must fit within tank');
assert(all(inpolygon(XX(:),YY(:),poly(:,1),poly(:,2))), ...
       'Imaging region must lie inside array');
[E,sideNum,sideParam,sideLength]=makeElements(poly,P.elementsPerSide,P.elementWidthFraction);
ne=size(E,1); Q=zeros(ne,nm); assigned=zeros(nm,1);
chosenK=zeros(nm,2); chosenPhase=zeros(nm,1);
activeCount=zeros(nm,1); maxPath=zeros(nm,1); minPath=zeros(nm,1);
% ROI corner bundle for identifying finite illuminated aperture.
roiCorners=[x(1) y(1);x(end) y(1);x(end) y(end);x(1) y(end);mean(x) mean(y)];
% Subsample ROI for complex gain calibration (not used as a target correction).
rr=unique(round(linspace(1,numel(y),min(23,numel(y)))));
cc=unique(round(linspace(1,numel(x),min(23,numel(x)))));
[Xcal,Ycal]=meshgrid(x(cc),y(rr));
Pcal=[Xcal(:),Ycal(:)];
travelMin=zeros(nm,1); travelMax=zeros(nm,1);

targetPlan=zeros(size(XX));
for m=1:nm
    d=[kx(m),ky(m)]/k(m);
    % Due to Hermitian symmetry cos(k.r+phi) = cos(-k.r-phi), choose direction
    % minimizing distance from supporting array side.
    opt1=backtraceBundle(roiCorners,d,poly);
    opt2=backtraceBundle(roiCorners,-d,poly);
    if opt2.coverage>opt1.coverage || ...
       (opt2.coverage==opt1.coverage && opt2.meanDistance<opt1.meanDistance)
        d=-d; phase(m)=-phase(m); opt=opt2;
    else
        opt=opt1;
    end
    chosenK(m,:)=k(m)*d; chosenPhase(m)=phase(m);
    s=opt.side;assigned(m)=s;
    candidate=find(sideNum==s);
    % Required intersection range plus a diffraction/aperture guard. If the
    % corner rays don't land on one side, use the complete chosen side.
    if opt.coverage==1 && all(isfinite(opt.alongRange))
        take=candidate(sideParam(candidate)>=opt.alongRange(1)-P.apertureGuard*P.lengthScale & ...
            sideParam(candidate)<=opt.alongRange(2)+P.apertureGuard*P.lengthScale);
    else
        take=candidate;
    end
    if numel(take)<P.minActiveElements
        center=mean(opt.alongRange);
        if ~isfinite(center), center=sideLength(s)/2; end
        [~,rank]=sort(abs(sideParam(candidate)-center));
        take=candidate(rank(1:min(numel(candidate),P.minActiveElements)));
    end
    activeCount(m)=numel(take);
    [Dcal,~]=elementGreen(Pcal,E(take,:),k(m),P.waterDepth*P.lengthScale);
    % q_j in metres: steer phase according to chosen plane-wave vector.
    steer=exp(1i*chosenK(m,:)*E(take,1:2)');
    % Uniform steering of selected elements, with finite-width piston
    % transfer from a linearized 2-D dipole Green model.
    desired=(amp(m)*exp(1i*(chosenK(m,:)*Pcal'+chosenPhase(m)))).';
    switch lower(P.driveStrategy)
        case 'uniform'
            shape=Dcal*steer(:);
            cal=(shape'*desired)/(shape'*shape+P.regularization*max(real(shape'*shape),eps));
            Q(take,m)=cal*steer(:);
        case 'independent'
            G=Dcal'*Dcal;
            lambda=P.driveRidge*real(trace(G))/size(G,1);
            Q(take,m)=(G+lambda*eye(size(G)))\(Dcal'*desired);
        otherwise
            error('P.driveStrategy must be uniform or independent.');
    end
    travelDistances=pdistMinMax(E(take,1:2),roiCorners);
    travelMin(m)=travelDistances(1);travelMax(m)=travelDistances(2);
    targetPlan=targetPlan+amp(m)*cos(chosenK(m,1)*XX+chosenK(m,2)*YY+chosenPhase(m));
end
% All envelope starts and ends are finite and explicitly defined.
ramp=P.riseCycles*T;
tTarget=max(travelMax./cg+ramp+P.holdExtraCycles*T)+P.startMargin;
tStart=tTarget-travelMax./cg-ramp-P.holdExtraCycles*T;
tEnd=tTarget-travelMin./cg+P.holdExtraCycles*T;
assert(all(tStart>=0) && all(tEnd>tStart));

% q_j(t) is PHYSICAL element displacement in metres, not water amplitude.
times=linspace(0,tTarget+P.extraTimeAfterFocus,ceil(max(500, ...
    16*(tTarget+P.extraTimeAfterFocus)*max(w)/(2*pi))));
q=zeros(ne,numel(times));
for m=1:nm
    temporal=real(Q(:,m)*exp(-1i*w(m)*(times-tTarget)));
    gate=raisedGate(times,tStart(m),tEnd(m),ramp(m));
    q=q+temporal.*gate;
end
vel=max(abs(diff(q,1,2)),[], 'all') / (times(2)-times(1));
fprintf('\nSTAGE 3 | array / drive synthesis\n');
fprintf('Modes used: %d of %d; target spectral omission RMS %.4g\n',nm,numel(allAmp),baselineError);
fprintf('Elements: %d, active/mode: %d..%d; array %s, inradius %.1f mm\n', ...
    ne,min(activeCount),max(activeCount),P.geometry,P.arrayInradius*P.lengthScale*1e3);
fprintf('t_target %.4g s | start times %.4g..%.4g s\n',tTarget,min(tStart),max(tStart));
fprintf('Max element displacement %.4g mm | speed %.4g mm/s\n',max(abs(q(:)))*1e3,vel*1e3);
maxKQ=max(k)*max(abs(q(:)));
fprintf('Conservative k_max * max|q| = %.4g (aim << 1)\n',maxKQ);
if maxKQ>0.2
    warning('Large drive steepness; this parameter set may violate the small-amplitude model.');
end
fprintf('Ideal gravity-wave frequency %.4g..%.4g Hz\n',min(w)/(2*pi),max(w)/(2*pi));

if P.showStagePlots
figure('Name','Figure 4 - elements and wave directions','Color','w');
subplot(1,2,1);hold on;axis image;grid on;
pc=[poly;poly(1,:)];plot(pc(:,1)*1e3,pc(:,2)*1e3,'k-','LineWidth',1.5);
scatter(E(:,1)*1e3,E(:,2)*1e3,12,sideNum,'filled');
rectangle('Position',[x(1),y(1),x(end)-x(1),y(end)-y(1)]*1e3,'EdgeColor','b');
rectangle('Position',[-P.tankHalfSize,2*P.tankHalfSize]*P.lengthScale*1e3,'LineStyle','--');
xlabel('x (mm)');ylabel('y (mm)');title('Piston elements and imaging ROI');
subplot(1,2,2);hold on;axis equal;grid on;
str=1:min(P.plotModes,nm);
quiver(zeros(numel(str),1),zeros(numel(str),1),chosenK(str,1)./k(str), ...
    chosenK(str,2)./k(str),0);xlim([-1.2 1.2]);ylim([-1.2 1.2]);
title('Travel directions, strongest modes');xlabel('k_x/k');ylabel('k_y/k');

end % Figure 4
if P.showStagePlots && P.showDriveSignals
    figure('Name','Figure 5 - element drive signals','Color','w');
    tiledlayout(2,2,'Padding','compact');
    pick=unique(round(linspace(1,ne,min(4,ne))));
    nexttile;plot(times,q(pick,:)'*1e3);grid on;
    xlabel('t (s)');ylabel('Piston displacement (mm)');title('Example q_j(t)');
    nexttile;imagesc(times,1:ne,q*1e3);axis xy;colorbar;
    xlabel('t (s)');ylabel('element index');title('All element drives (mm)');
    nexttile;plot(times,mean(abs(q),1)*1e3);grid on;
    xlabel('t (s)');ylabel('Mean |q_j| (mm)');title('Mean displacement');
    nexttile;Fs=1/(times(2)-times(1));nfft=numel(times);
    fq=(0:floor(nfft/2))*(Fs/nfft);
    pwr=mean(abs(fft(q,[],2)).^2,1);
    semilogy(fq,pwr(1:numel(fq))+eps);grid on;
    xlim([0,min(Fs/2,max(w)/(2*pi)*2.5)]);
    xlabel('f (Hz)');ylabel('Drive power (arb.)');title('Drive FFT');
end

%% ---------------- STAGE 4: INDEPENDENT FORWARD FIELD -------------------
% The forward evaluator receives ONLY E, Q, omega, envelopes, and t.
% It never reads the target FFT coefficients or ideal reference surface.
%% ROI evaluation at target time
roiPts=[XX(:),YY(:)];
etaOut=forwardField(roiPts,tTarget,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget, ...
    P.waterDepth*P.lengthScale);
etaForward=reshape(etaOut,size(XX));
heightErr=relRMS(etaForward,etaReference);
fullErr=relRMS(etaForward,etaFull);
dx=mean(diff(x));dy=mean(diff(y));
[gradErr,lapErr]=derivativeErrors(etaReference,etaForward,dx,dy);
fprintf('\nSTAGE 4 | independent Green-function forward model\n');
fprintf('Ideal selected-mode vs full target RMS: %.4g\n',baselineError);
fprintf('Driven surface vs selected-mode target RMS: %.4g\n',heightErr);
fprintf('Driven surface vs full target RMS: %.4g\n',fullErr);
fprintf('Driven surface gradient RMS: %.4g | Laplacian RMS: %.4g\n',gradErr,lapErr);
fprintf('WARNING: Dipole Green model is a simplified linear radiation model, not a fully verified piston BVP.\n');

if P.showStagePlots
figure('Name','Figure 7 - target vs independently propagated waves','Color','w');
tiledlayout(2,2,'Padding','compact');
nexttile; imagesc(x*1e3,y*1e3,etaFull*1e3);axis image xy;colorbar;
title('Original target (mm)');xlabel('x (mm)');ylabel('y (mm)');
nexttile; imagesc(x*1e3,y*1e3,etaReference*1e3);axis image xy;colorbar;
title(sprintf('Selected %d modes (mm)',nm));xlabel('x (mm)');ylabel('y (mm)');
nexttile; imagesc(x*1e3,y*1e3,etaForward*1e3);axis image xy;colorbar;
title('Driven array forward simulation (mm)');xlabel('x (mm)');ylabel('y (mm)');
nexttile; imagesc(x*1e3,y*1e3,(etaForward-etaReference)*1e3);axis image xy;colorbar;
title('Array-model error (mm)');xlabel('x (mm)');ylabel('y (mm)');

% Plot whole-domain transient snapshots, created strictly from source drives.
tankX=linspace(-P.tankHalfSize(1),P.tankHalfSize(1),P.tankGridN)*P.lengthScale;
tankY=linspace(-P.tankHalfSize(2),P.tankHalfSize(2),P.tankGridN)*P.lengthScale;
[TX,TY]=meshgrid(tankX,tankY);
frameT=linspace(0,tTarget+P.extraTimeAfterFocus,P.frameCount);
plotInd=unique(round(linspace(1,numel(frameT),6)));
figure('Name','Figure 6 - time evolution from source drives','Color','w');
tiledlayout(2,3,'Padding','compact');
for p=1:numel(plotInd)
    tp=frameT(plotInd(p));
    z=forwardField([TX(:),TY(:)],tp,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget, ...
        P.waterDepth*P.lengthScale);
    nexttile;
    imagesc(tankX*1e3,tankY*1e3,reshape(z,size(TX))*1e3);
    axis image xy;hold on;plot(pc(:,1)*1e3,pc(:,2)*1e3,'w-');
    rectangle('Position',[x(1),y(1),x(end)-x(1),y(end)-y(1)]*1e3,'EdgeColor','k');
    title(sprintf('t = %.3f s',tp));xlabel('x (mm)');ylabel('y (mm)');
end
if P.saveAnimation
    f=figure('Name','Animated propagation','Color','w');
    for p=1:numel(frameT)
        z=forwardField([TX(:),TY(:)],frameT(p),E,Q,k,w,cg,tStart,tEnd,ramp,tTarget, ...
            P.waterDepth*P.lengthScale);
        imagesc(tankX*1e3,tankY*1e3,reshape(z,size(TX))*1e3);
        axis image xy;colorbar;title(sprintf('t = %.3f s',frameT(p)));
        drawnow;
        fr=getframe(f); [im,map]=rgb2ind(frame2im(fr),256);
        if p==1
            imwrite(im,map,P.animationFile,'gif','LoopCount',Inf,'DelayTime',.12);
        else
            imwrite(im,map,P.animationFile,'gif','WriteMode','append','DelayTime',.12);
        end
    end
    fprintf('Saved animation: %s\n',P.animationFile);
end

end % Figures 6 and 7 / water animation
%% ---------------- ANIMATED PISTON BOARD VIEW -----------------------------
% The left panel shows water computed by the same independent forwardField
% evaluator as Stage 4. The right panel uses the EXACT stored q_j(t).
% Only the drawn board excursion is magnified, never the physical drive.
if P.showStagePlots && (P.showPistonAnimation || P.savePistonAnimation)
    visualizePistons(P,poly,E,sideNum,sideParam,sideLength,assigned,Q, ...
        times,q,tTarget,tankX,tankY,TX,TY,x,y, ...
        k,w,cg,tStart,tEnd,ramp);
end

out=struct('P',P,'x',x,'y',y,'etaFull',etaFull,'etaReference',etaReference, ...
    'etaForward',etaForward,'E',E,'Q',Q,'q',q,'times',times,'k',k,'omega',w, ...
    'cg',cg,'chosenK',chosenK,'chosenPhase',chosenPhase,'assigned',assigned, ...
    'tStart',tStart,'tEnd',tEnd,'tTarget',tTarget,'baselineError',baselineError, ...
    'forwardError',heightErr,'fullTargetError',fullErr,'gradientError',gradErr, ...
    'curvatureError',lapErr);
save(P.outputFile,'out','-v7');
fprintf('Saved Stage 3–4 results to %s\n',P.outputFile);

end % main function
%% ---------------- LOCAL FUNCTIONS --------------------------------------

function visualizePistons(P,poly,E,sideNum,sideParam,sideLength,assigned,Q, ...
    times,q,tTarget,tankX,tankY,TX,TY,x,y,k,w,cg,tStart,tEnd,ramp)
% Synchronized 2-panel animation. All coordinates in m internally.
% To make 0.2 mm motions visible next to a 400 mm array side, the
% right-side board motion is shown with an explicit visual magnification.
    if isnumeric(P.pistonSide)
        sid=P.pistonSide;
    else
        % Select by actual motion, not by how many Fourier modes are assigned.
        rmsPerElement=sqrt(mean(q.^2,2));
        sideEnergy=accumarray(sideNum(:),rmsPerElement.^2, ...
            [size(poly,1),1],@sum,0);
        [~,sid]=max(sideEnergy);
    end
    assert(isscalar(sid) && sid>=1 && sid<=size(poly,1) && sid==round(sid), ...
        'P.pistonSide must be auto or a valid side index');
    loc=find(sideNum==sid);
    [along,ord]=sort(sideParam(loc));loc=loc(ord);
    bwidth=E(loc,5);
    L=sideLength(sid);
    motionMax=max(abs(q(loc,:)),[],'all')*P.pistonMagnification;
    boardRange=max([motionMax*1.3, 0.002]);
    % Important: a 60-frame movie spanning several seconds severely aliases
    % 10--300 Hz piston motions. Show a short high-time-resolution interval.
    if strcmpi(P.pistonTimeView,'focus')
        % Select the strongest mode on the displayed side. An individual
        % element can carry many frequencies; this is a useful time scale.
        modeStrength=sum(abs(Q(loc,:)).^2,1);
        [~,dominantMode]=max(modeStrength);
        fRef=w(dominantMode)/(2*pi);
        window=P.pistonCyclesToShow/max(fRef,eps);
        tLeft=max(0,tTarget-window/2);
        tRight=min(times(end),tTarget+window/2);
        frameTimes=linspace(tLeft,tRight,P.pistonFrameCount);
        % Warn if sampling cannot resolve the highest actively driven freq.
        activeModes=find(modeStrength>max(modeStrength)*1e-4);
        if ~isempty(activeModes) && numel(frameTimes)>1
            fMax=max(w(activeModes))/(2*pi);
            fsAnim=1/(frameTimes(2)-frameTimes(1));
            if fsAnim<2*fMax
                warning('Piston animation frame sampling %.2f Hz < 2*fmax=%.2f Hz; increase P.pistonFrameCount.',fsAnim,2*fMax);
            end
        end
    elseif strcmpi(P.pistonTimeView,'full')
        frameTimes=linspace(0,tTarget+P.extraTimeAfterFocus,P.pistonFrameCount);
    else
        error('P.pistonTimeView must be focus or full');
    end
    [~,focusIdx]=min(abs(frameTimes-tTarget));
    if tTarget>=frameTimes(1) && tTarget<=frameTimes(end)
        frameTimes(focusIdx)=tTarget;
    end
    maxQ=max(abs(q(:)));
    f=figure('Name','Figure 8 - animated piston boards and water waves','Color','w');
    set(f,'Position',[100 100 1250 580]);
    lay=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
    ax1=nexttile(lay,1);ax2=nexttile(lay,2);
    pc=[poly;poly(1,:)];
    cmap=parula(256);
    for ii=1:numel(frameTimes)
        tt=frameTimes(ii);
        z=forwardField([TX(:),TY(:)],tt,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget, ...
            P.waterDepth*P.lengthScale);
        qNow=interp1(times,q',tt,'linear',0)';
        cla(ax1);cla(ax2);
        imagesc(ax1,tankX*1e3,tankY*1e3,reshape(z,size(TX))*1e3);
        set(ax1,'YDir','normal');axis(ax1,'image');hold(ax1,'on');
        plot(ax1,pc(:,1)*1e3,pc(:,2)*1e3,'w-','LineWidth',1.4);
        rectangle(ax1,'Position',[x(1),y(1),x(end)-x(1),y(end)-y(1)]*1e3, ...
            'EdgeColor','k','LineWidth',1.2);
        % Selected array side is highlighted independently of board displacement.
        v1=poly(sid,:);v2=poly(mod(sid,size(poly,1))+1,:);
        plot(ax1,[v1(1) v2(1)]*1e3,[v1(2) v2(2)]*1e3,'m-','LineWidth',2.5);
        xlim(ax1,[min(tankX) max(tankX)]*1e3);
        ylim(ax1,[min(tankY) max(tankY)]*1e3);
        xlabel(ax1,'x (mm)');ylabel(ax1,'y (mm)');
        title(ax1,sprintf('Wave field at t = %.3f s',tt));
        colormap(ax1,cmap);colorbar(ax1);
        % Draw each piston as a thin rectangular board, translated along
        % the side's inward normal. Horizontal axis is side arclength.
        hold(ax2,'on');
        plot(ax2,[0 L]*1e3,[0 0],'k--','LineWidth',1.0);
        for jj=1:numel(loc)
            j=loc(jj);
            yc=P.pistonMagnification*qNow(j)*1e3;
            xleft=(along(jj)-bwidth(jj)/2)*1e3;
            xright=(along(jj)+bwidth(jj)/2)*1e3;
            hw=P.pistonBoardThickness_mm; % VISUAL only; thickness does not enter solver
            if abs(qNow(j)) < 1e-15
                face=[0.45 0.55 0.65];
            elseif qNow(j)>0
                face=[0.13 0.56 0.82];
            else
                face=[0.92 0.42 0.22];
            end
            patch(ax2,[xleft xright xright xleft], ...
                [yc-hw/2 yc-hw/2 yc+hw/2 yc+hw/2],face, ...
                'EdgeColor','none');
        end
        if P.pistonShowTrace
            % Join the centers of boards: a readable displacement profile.
            plot(ax2,along*1e3,P.pistonMagnification*qNow(loc)*1e3, ...
                'k-','LineWidth',2.5);
        end
        xlim(ax2,[0 L]*1e3);
        ylim(ax2,[-boardRange boardRange]*1e3);
        xlabel(ax2,'Along selected side (mm)');
        ylabel(ax2,sprintf('Inward board displacement (%gx, mm)',P.pistonMagnification));
        title(ax2,sprintf('Side %d: %d boards | max on side %.3g mm | max all %.3g mm', ...
            sid,numel(loc),max(abs(q(loc,:)),[],'all')*1e3,maxQ*1e3));
        grid(ax2,'on');box(ax2,'on');
        if abs(tt-tTarget)<1e-10
            title(lay,sprintf('Target instant t = %.3f s  (board motion exaggerated %gx)', ...
                tTarget,P.pistonMagnification));
        else
            title(lay,sprintf('Piston motion + water surface  |  t = %.3f s  |  boards %gx visual only', ...
                tt,P.pistonMagnification));
        end
        drawnow;
        if P.savePistonAnimation
            frame=getframe(f);
            [im,map]=rgb2ind(frame2im(frame),256);
            if ii==1
                imwrite(im,map,P.pistonAnimationFile,'gif', ...
                    'LoopCount',Inf,'DelayTime',.10);
            else
                imwrite(im,map,P.pistonAnimationFile,'gif', ...
                    'WriteMode','append','DelayTime',.10);
            end
        end
        if P.showPistonAnimation && ~P.savePistonAnimation
            pause(P.pistonPlaybackPause);
        end
        if ~isgraphics(f),break;end
    end
    if P.savePistonAnimation
        fprintf('Saved piston/wave GIF: %s\n',P.pistonAnimationFile);
    end
end

function R=makeDemo(pat)
    N=128; L=.100;
    x=(-N/2:N/2-1)*L/N;y=x;
    [X,Y]=meshgrid(x,y);
    switch lower(pat)
        case 'single', K=[4 2];A=.18e-3; ph=.35;
        case 'two',K=[4 0;0 3];A=[.16e-3;.12e-3];ph=[.25;-.7];
        case 'mixed',K=[3 1;6 -4;0 7];A=[.14e-3;.08e-3;.05e-3];ph=[.2;-.8;1.1];
        otherwise,error('Invalid P.demo');
    end
    if isvector(K) && numel(K)==2, K=reshape(K,1,2);end
    R.x=x;R.y=y;R.kx=2*pi*K(:,1)/L;R.ky=2*pi*K(:,2)/L;
    R.waveAmplitude=A(:);R.phase=ph(:);
    R.eta=zeros(size(X));
    for m=1:numel(A)
        R.eta=R.eta+A(m)*cos(R.kx(m)*X+R.ky(m)*Y+ph(m));
    end
end
function [w,cg,cp]=gravityDispersion(k,d,g)
    kd=k*d; th=tanh(kd);
    w=sqrt(g*k.*th);cp=w./k;
    cg=(g.*th+g*k*d.*(1-th.^2))./(2*w);
end
function poly=arrayPolygon(kind,r,rot)
    if strcmpi(kind,'triangle'),ns=3;ang=pi/2;rad=2*r;
    elseif strcmpi(kind,'square'),ns=4;ang=pi/4;rad=r*sqrt(2);
    else,error('geometry must be triangle or square');end
    th=ang+(0:ns-1)'*2*pi/ns+rot*pi/180;
    poly=rad*[cos(th),sin(th)];
end
function [E,sideNum,sideParam,Ls]=makeElements(poly,counts,widthRatio)
    ns=size(poly,1);
    E=[];sideNum=[];sideParam=[];Ls=zeros(ns,1);
    for s=1:ns
        A=poly(s,:);B=poly(mod(s,ns)+1,:);
        tangent=(B-A)/norm(B-A); L=norm(B-A);Ls(s)=L;
        n=[-tangent(2),tangent(1)];
        if dot(n,-(A+B)/2)<0,n=-n;end
        pitch=L/counts;param=((1:counts)'-0.5)*pitch;
        xy=A+param*tangent;
        E=[E;xy,repmat(n,counts,1),repmat(pitch*widthRatio,counts,1)]; %#ok<AGROW>
        sideNum=[sideNum;ones(counts,1)*s]; %#ok<AGROW>
        sideParam=[sideParam;param]; %#ok<AGROW>
    end
end
function opt=backtraceBundle(roiPts,d,poly)
    np=size(roiPts,1);nside=size(poly,1);
    where=zeros(np,1);lens=inf(np,1);alongs=nan(np,1);
    for p=1:np
        q=roiPts(p,:);
        for s=1:nside
            a=poly(s,:);b=poly(mod(s,nside)+1,:);v=b-a;
            % q - t*d = a + z*v; t>0, 0<=z<=1
            M=[-d(:),-v(:)];
            if abs(det(M))<1e-12,continue;end
            z=M\(a-q)';t=z(1);u=z(2);
            if t>0 && u>=-1e-8 && u<=1+1e-8 && t<lens(p)
                lens(p)=t;where(p)=s;alongs(p)=u*norm(v);
            end
        end
    end
    hits=where(where>0);
    opt.coverage=0;opt.side=1;opt.meanDistance=Inf;opt.alongRange=[NaN NaN];
    if isempty(hits),return;end
    ct=accumarray(hits,1,[nside 1]);[hitsBest,opt.side]=max(ct);
    opt.coverage=hitsBest/np;
    keep=where==opt.side;
    opt.meanDistance=mean(lens(keep));
    opt.alongRange=[min(alongs(keep)),max(alongs(keep))];
end
function range=pdistMinMax(e,pts)
    dx=pts(:,1)-e(:,1)';dy=pts(:,2)-e(:,2)';r=hypot(dx,dy);
    range=[min(r(:)),max(r(:))];
end
function [D,r]=elementGreen(pts,e,k,depth)
    % 2-D outgoing-wave normal-dipole Green surrogate.
    % E columns [x,y,inward nx,inward ny,element width].
    rx=pts(:,1)-e(:,1)';ry=pts(:,2)-e(:,2)';r=hypot(rx,ry);
    % Physically elements have finite width; near-field clipped at half-width.
    rSafe=max(r,e(:,5)'/2);
    cosIn=(rx.*e(:,3)'+ry.*e(:,4)')./max(r,eps);
    cosIn=max(cosIn,0); % no outward radiation in first wall model
    kd=k*depth;
    % Classical finite-depth piston wave height/stroke transfer H/S,
    % applied here as a mode-dependent gain to the dipole surrogate.
    piston=4*sinh(kd)^2/(sinh(2*kd)+2*kd);
    % Stable deep-water limit, avoiding huge hyperbolic-function overflow.
    if kd>25,piston=2;end
    % Finite width averaged across the element tangent for propagating angle.
    transverse=sqrt(max(0,1-cosIn.^2));
    z=.5*k.*e(:,5)'.*transverse;
    sincZ=ones(size(z));mask=abs(z)>1e-10;sincZ(mask)=sin(z(mask))./z(mask);
    D= (1i/4)*besselh(1,1,k*rSafe).*(k.*e(:,5)').* ...
        piston.*cosIn.*sincZ;
end
function val=forwardField(pts,t,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget,depth)
    val=zeros(size(pts,1),1);
    nm=numel(k);
    for m=1:nm
        active=find(Q(:,m)~=0);
        if isempty(active),continue;end
        [D,rr]=elementGreen(pts,E(active,:),k(m),depth);
        % Group-delay envelope evaluated at each source-to-observer distance.
        delayed=t-rr/cg(m);
        gate=raisedGate(delayed,tStart(m),tEnd(m),ramp(m));
        % Frequency-domain carrier exp(ikr-iwt) contained in D.
        v=(D.*gate)*Q(active,m);
        val=val+real(v*exp(-1i*w(m)*(t-tTarget)));
    end
end
function z=raisedGate(t,t0,t1,rise)
    % Raised cosine ramp in/out; plateau when t0+rise <= t <= t1-rise.
    z=zeros(size(t));
    up=(t>=t0 & t<t0+rise);
    z(up)=.5-.5*cos(pi*(t(up)-t0)/rise);
    mid=(t>=t0+rise & t<=t1-rise);
    z(mid)=1;
    down=(t>t1-rise & t<=t1);
    z(down)=.5-.5*cos(pi*(t1-t(down))/rise);
end
function e=relRMS(a,b)
    e=norm(a(:)-b(:))/max(norm(b(:)),eps);
end
function [gErr,cErr]=derivativeErrors(a,b,dx,dy)
    [ax,ay]=gradient(a,dx,dy);[bx,by]=gradient(b,dx,dy);
    gErr=sqrt(sum((ax(:)-bx(:)).^2+(ay(:)-by(:)).^2)/ ...
        max(sum(ax(:).^2+ay(:).^2),eps));
    [axx,~]=gradient(ax,dx,dy);[~,ayy]=gradient(ay,dx,dy);
    [bxx,~]=gradient(bx,dx,dy);[~,byy]=gradient(by,dx,dy);
    cErr=relRMS(bxx+byy,axx+ayy);
end
