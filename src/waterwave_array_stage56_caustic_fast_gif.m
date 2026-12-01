%% WATER-WAVE ARRAY | Stage 5-6 : reflections + independent optical imaging
% Run waterwave_array_stage34_piston_viz_fixed.m first to produce stage34_results.mat.
% Then run THIS script. It does not alter the optimized element drives.
%
% Stage 5: first-order rigid rectangular-wall image-source approximation.
%   The image-source model is not a complete finite-tank hydrodynamic BVP:
%   only single bounces, no multiple bounces or source-wall feedback.
%   The source kernel is the same surrogate used in Stage 4, so this is a
%   model-consistent reflection stress test rather than independent CFD.
%
% Stage 6: independent vector Snell ray tracing from each computed h(x,y),
%   and bilinear screen-energy deposition. The optical forward model does
%   NOT use target ray mappings or the target caustic field C.
%   Assumes uniform vertical incident light, air -> water, z up and rays -z,
%   water surface z=h(x,y), screen z=-H. No diffraction or Fresnel losses.
%
% MATLAB R2019b+ | base MATLAB (no specialized toolbox).
% Timeline optimization: spatial chunking and Hankel-kernel reuse across frames.
clear; close all; clc;

%% ---------------- USER SETTINGS ----------------------------------------
S.inputFile='stage34_results.mat';
S.reflectivity=1.0;               % rigid wall amplitude reflection, 0..1
S.enableReflections=false;         % FAST DEFAULT: turn on later for reflection analysis
S.plotResults=true;
S.showReflectionSnapshots=false; % optional propagation time slices with reflections
S.snapshotGridN=65;
S.snapshotTimeFractions=[0.55 0.8 1.0]; % fractions of t_target
S.optics=true;
S.opticalIndex=1.33;              % refractive index of water
S.screenDepth_m=0.100;            % original-scale distance to screen
S.screenWidth_m=0.100;            % original-scale square screen width
S.screenN=128;
S.rayOversample=3;                 % Figure 9 preview sampling; increase to 5 for final
S.opticalSequence=true;           % render a time sequence of caustic frames around t_target
S.opticalSequenceFrameCount=25;   % use an odd number to include t_target exactly
S.opticalSequenceStep_s=0.01;       % [] -> auto from dominant period, otherwise fixed time step (s)
S.opticalSequenceMatchMean=true;  % mean-normalize each frame to the ideal central ROI mean
S.opticalSequenceShowDirect=true; % top row: direct-only caustics
S.opticalSequenceShowReflected=false; % expensive; enable only if reflected sequence is needed
S.opticalSequenceGridStride=2;    % preview: 2 -> every other ROI grid point, final quality: 1
S.opticalSequenceRayOversample=3; % preview: 2-3, final: 5
S.opticalSequenceChunkPoints=256; % cache one small spatial tile at a time
S.opticalSequenceDisplayPercentile=99.0; % robust SHARED grayscale ceiling, 100 = original global maximum
S.opticalSequenceDisplayGamma=0.70; % <1 brightens midtones (display ONLY); 1 = linear
S.opticalSequenceSaveGIF=true;     % export already computed frames, no new Green/Snell evaluations
S.opticalSequenceGIFFile='caustic_sequence.gif'; % suffix _direct/_reflected for separate rows
S.opticalSequenceGIFDelay_s=0.20; % playback delay per frame (not physical dt)
S.opticalSequenceGIFScale=1;       % integer upscale for PPT display
S.opticalCentralFraction=0.75;    % central fraction of ROI width for comparison
S.saveResults=true;
S.outputFile='stage56_results.mat';
% Optional: include separate Stage 3-4 output files to compare geometries.
% Generate each by running Stage 3-4 after changing P.geometry, inradius,
% elementsPerSide or driveStrategy, and SAVING to a different P.outputFile.
S.compareFiles={};                 % e.g. {'triangle_36.mat','square_36.mat'}

%% ---------------- LOAD AND VALIDATE ------------------------------------
assert(isfile(S.inputFile),'Stage 3-4 output file not found: %s',S.inputFile);
assert(S.reflectivity>=0 && S.reflectivity<=1,'Reflection amplitude must be within [0,1].');
assert(S.screenN>=8 && S.rayOversample>=1,'Invalid screen/ray resolution');
assert(S.opticalSequenceGridStride>=1 && S.opticalSequenceRayOversample>=1);
assert(S.opticalSequenceChunkPoints>=1);
assert(S.opticalSequenceDisplayPercentile>0 && S.opticalSequenceDisplayPercentile<=100);
assert(S.opticalSequenceDisplayGamma>0 && isfinite(S.opticalSequenceDisplayGamma));
assert(S.opticalSequenceGIFDelay_s>0 && S.opticalSequenceGIFScale>=1);
assert(S.opticalIndex>1 && S.screenDepth_m>0 && S.screenWidth_m>0);

raw=load(S.inputFile,'out');
assert(isfield(raw,'out'),'MAT file must contain the variable out');
out=raw.out;
checkFields={'P','x','y','etaFull','etaReference','etaForward','E','Q', ...
    'k','omega','cg','tStart','tEnd','tTarget'};
assert(all(isfield(out,checkFields)), ...
    'The MAT output is missing required Stage 3-4 fields.');
P=out.P;
assert(size(out.Q,1)==size(out.E,1),'Q/E element mismatch');
x=out.x(:)';y=out.y(:)';
[XX,YY]=meshgrid(x,y);
assert(isequal(size(out.etaFull),size(XX)), 'Target size mismatch');
assert(numel(x)>=5 && numel(y)>=5 && all(diff(x)>0) && all(diff(y)>0));
dx=mean(diff(x));dy=mean(diff(y));
assert(max(abs(diff(x)-dx))<1e-6*dx && max(abs(diff(y)-dy))<1e-6*dy);
H=P.waterDepth*P.lengthScale;
roiPts=[XX(:),YY(:)];
if isfield(P,'tankHalfSize')
    tankHalf=P.tankHalfSize*P.lengthScale;
else
    error('Stage 3-4 output does not contain tank half-size.');
end
if isfield(P,'riseCycles')
    ramp=P.riseCycles*2*pi./out.omega;
else
    error('Missing riseCycles for reconstructing source envelope.');
end
fprintf('STAGE 5-6 | file: %s | ROI %d x %d | elements %d | modes %d\n', ...
    S.inputFile,numel(y),numel(x),size(out.E,1),numel(out.k));

%% ---------------- STAGE 5: ONE-BOUNCE WALL REFLECTIONS ------------------
% Image source at mirrored position, with reflected in-plane source normal.
% For an ideal rigid wall, free-surface potential has a Neumann-type image.
% The clipped directional surrogate and envelope propagation are approximate.
etaDirect=out.etaForward;
etaRef=zeros(size(etaDirect));
wallNames={'left','right','bottom','top'};
wallEnergy=zeros(4,1);
arrivals=zeros(4,2);
if S.enableReflections && S.reflectivity~=0
    for iw=1:4
        Ev=reflectElements(out.E,tankHalf,iw);
        [zR,minDelay,maxDelay]=reflectedField(roiPts,out.tTarget,Ev, ...
            out.Q,out.k,out.omega,out.cg,out.tStart,out.tEnd,ramp, ...
            out.tTarget,H);
        etaOne=reshape(S.reflectivity*zR,size(etaDirect));
        etaRef=etaRef+etaOne;
        wallEnergy(iw)=norm(etaOne(:))/max(norm(etaDirect(:)),eps);
        arrivals(iw,:)=[min(out.tStart)+minDelay,max(out.tStart)+maxDelay];
    end
end
etaWithReflection=etaDirect+etaRef;
errDirect=relRMS(etaDirect,out.etaFull);
errReflection=relRMS(etaWithReflection,out.etaFull);
reflectionNorm=relRMS(etaWithReflection,etaDirect);
[gradDirect,curvDirect]=derivativeErrors(out.etaFull,etaDirect,dx,dy);
[gradWithRef,curvWithRef]=derivativeErrors(out.etaFull,etaWithReflection,dx,dy);
fprintf('\nSTAGE 5 | first-bounce rigid-wall image-source approximation\n');
fprintf('  Reference target error, direct only: %.6g\n',errDirect);
fprintf('  Reference target error, with first reflection: %.6g\n',errReflection);
fprintf('  Relative reflected field magnitude: %.6g\n',reflectionNorm);
fprintf('  Gradient relative RMS direct/reflected: %.6g / %.6g\n',gradDirect,gradWithRef);
fprintf('  Laplacian relative RMS direct/reflected: %.6g / %.6g\n',curvDirect,curvWithRef);
for iw=1:4
    fprintf('  %-6s contribution/|direct| %.4g | crude first-arrival %.3g s\n', ...
        wallNames{iw},wallEnergy(iw),arrivals(iw,1));
end
fprintf('  NOTE: one-bounce approximation, not a complete tank BVP.\n');

if S.plotResults
    figure('Name','Figure 8 - first-order reflected water surface','Color','w');
    tiledlayout(2,3,'Padding','compact','TileSpacing','compact');
    fields={out.etaFull,etaDirect,etaWithReflection,etaRef, ...
        etaDirect-out.etaFull,etaWithReflection-out.etaFull};
    tt={'Target surface','Direct-only','Including first reflection', ...
        'Reflected contribution','Direct minus target','Reflected minus target'};
    clim=max(abs(out.etaFull(:)));
    for ip=1:6
        ax=nexttile;
        imagesc(ax,x*1e3,y*1e3,fields{ip}*1e3);
        axis(ax,'image');set(ax,'YDir','normal');colorbar(ax);
        if ip<=3 && clim>0,caxis(ax,[-clim clim]*1e3);end
        title(ax,tt{ip});xlabel(ax,'x (mm)');ylabel(ax,'y (mm)');
    end
end

%% Optional time snapshots across the rectangular tank (first bounce only).
% Keep off by default: this evaluates five propagators across every snapshot.
if S.showReflectionSnapshots
    tx=linspace(-tankHalf(1),tankHalf(1),S.snapshotGridN);
    ty=linspace(-tankHalf(2),tankHalf(2),S.snapshotGridN);
    [TX,TY]=meshgrid(tx,ty);
    tankPts=[TX(:),TY(:)];
    tf=S.snapshotTimeFractions(:)'*out.tTarget;
    figure('Name','Figure 8b - transient direct/reflected tank fields','Color','w');
    tiledlayout(2,numel(tf),'Padding','compact');
    for jt=1:numel(tf)
        tcur=tf(jt);
        direct=reshape(forwardField(tankPts,tcur,out.E,out.Q,out.k, ...
            out.omega,out.cg,out.tStart,out.tEnd,ramp,out.tTarget,H),size(TX));
        reflection=zeros(size(direct));
        if S.enableReflections && S.reflectivity~=0
            for iw=1:4
                Ev=reflectElements(out.E,tankHalf,iw);
                zz=forwardField(tankPts,tcur,Ev,out.Q,out.k,out.omega, ...
                    out.cg,out.tStart,out.tEnd,ramp,out.tTarget,H);
                reflection=reflection+S.reflectivity*reshape(zz,size(TX));
            end
        end
        for nr=1:2
            ax=nexttile((nr-1)*numel(tf)+jt);
            if nr==1,z=direct;else,z=direct+reflection;end
            imagesc(ax,tx*1e3,ty*1e3,z*1e3);
            axis(ax,'image');set(ax,'YDir','normal');colorbar(ax);
            xlabel(ax,'x (mm)');ylabel(ax,'y (mm)');
            if nr==1,label='Direct';else,label='First reflections';end
            title(ax,sprintf('%s, t=%.3f s',label,tcur));
        end
    end
end

%% ---------------- STAGE 6: INDEPENDENT OPTICAL FORWARD ------------------
optics=struct();
if S.optics
    opticalDepth=S.screenDepth_m*P.lengthScale;
    screenWidth=S.screenWidth_m*P.lengthScale;
    sGrid=-screenWidth/2+((0:S.screenN-1)+0.5)*screenWidth/S.screenN;
    optArgs={x,y,sGrid,opticalDepth,S.opticalIndex,S.rayOversample};
    [Iideal,f0]=rayTraceImage(out.etaFull,optArgs{:});
    [Idirect,fd]=rayTraceImage(etaDirect,optArgs{:});
    [Ireflect,fr]=rayTraceImage(etaWithReflection,optArgs{:});
    [SU,SV]=meshgrid(sGrid,sGrid);
    centralHalf=S.opticalCentralFraction*min([max(x)-min(x),max(y)-min(y)])/2;
    centralMask=(abs(SU)<=centralHalf & abs(SV)<=centralHalf);
    [Idirect,facD]=matchMean(Idirect,Iideal,centralMask);
    [Ireflect,facR]=matchMean(Ireflect,Iideal,centralMask);
    [intErrD,contrastErrD]=imageErrors(Idirect,Iideal,centralMask);
    [intErrR,contrastErrR]=imageErrors(Ireflect,Iideal,centralMask);
    fprintf('\nSTAGE 6 | independent Snell-law screen illumination\n');
    fprintf('  Valid ray ratio ideal/direct/reflect: %.3f / %.3f / %.3f\n', ...
        f0.valid,fd.valid,fr.valid);
    fprintf('  Deposited power ratio ideal/direct/reflect: %.3f / %.3f / %.3f\n', ...
        f0.captured,fd.captured,fr.captured);
    fprintf('  Image RMS (central ROI, mean-adjusted): direct %.6g, reflected %.6g\n', ...
        intErrD,intErrR);
    fprintf('  Image CONTRAST RMS: direct %.6g, reflected %.6g\n', ...
        contrastErrD,contrastErrR);
    fprintf('  Mean brightness factors direct/reflected: %.6g / %.6g\n',facD,facR);
    fprintf('  NOTE: geometrical optics; source uniform and optical screen fixed.\n');

    % --- Optional caustic sequence with cached, chunked wave propagation ---
    seq=struct();
    if S.opticalSequence
        Tm=2*pi./out.omega(:);
        if isempty(S.opticalSequenceStep_s)
            weights=sum(abs(out.Q),1).';
            if ~any(weights>0), weights=ones(size(Tm)); end
            Tdom=sum(weights.*Tm)/sum(weights);
            dtSeq=0.15*Tdom;
        else
            assert(isscalar(S.opticalSequenceStep_s) && ...
                isfinite(S.opticalSequenceStep_s) && S.opticalSequenceStep_s>0, ...
                'opticalSequenceStep_s must be empty or a positive scalar');
            dtSeq=S.opticalSequenceStep_s;
        end
        nF=round(S.opticalSequenceFrameCount);
        assert(nF>=3 && mod(nF,2)==1, ...
            'Choose an odd opticalSequenceFrameCount >= 3');
        tSeq=out.tTarget+(-(nF-1)/2:(nF-1)/2)*dtSeq;
        nRows=double(S.opticalSequenceShowDirect)+double(S.opticalSequenceShowReflected);
        assert(nRows>=1,'Enable at least one of ShowDirect / ShowReflected');

        % Preview grid changes only temporal visualization, NOT Figure 9 or Stage 5.
        stride=round(S.opticalSequenceGridStride);
        ix=unique([1:stride:numel(x),numel(x)]);
        iy=unique([1:stride:numel(y),numel(y)]);
        xSeq=x(ix);ySeq=y(iy);
        [Xsq,Ysq]=meshgrid(xSeq,ySeq);
        seqPts=[Xsq(:),Ysq(:)];
        nPts=numel(Xsq);
        fprintf('  Caustic sequence: %d frames; dt=%.5g s; ROI %d x %d; points/chunk=%d\n', ...
            nF,dtSeq,numel(ySeq),numel(xSeq),S.opticalSequenceChunkPoints);
        fprintf('  Precomputing Green kernels once per mode, geometry and spatial chunk.\n');
        tic;
        [zSeqD]=forwardFieldManyCached(seqPts,tSeq,out.E,out.Q, ...
            out.k,out.omega,out.cg,out.tStart,out.tEnd,ramp, ...
            out.tTarget,H,round(S.opticalSequenceChunkPoints));
        zSeqR=zSeqD;
        if S.opticalSequenceShowReflected && S.enableReflections && S.reflectivity~=0
            for iw=1:4
                Ev=reflectElements(out.E,tankHalf,iw);
                zWall=forwardFieldManyCached(seqPts,tSeq,Ev,out.Q, ...
                    out.k,out.omega,out.cg,out.tStart,out.tEnd,ramp, ...
                    out.tTarget,H,round(S.opticalSequenceChunkPoints));
                zSeqR=zSeqR+S.reflectivity*zWall;
                fprintf('    Reflected wall %d/4 completed.\n',iw);
            end
        end
        fprintf('  Cached Green sequence completed (%.2f s).\n',toc);
        centerFrame=(nF+1)/2;
        etaCheck=out.etaForward(iy,ix);
        centerRelative=norm(zSeqD(:,centerFrame)-etaCheck(:))/max(norm(etaCheck(:)),eps);
        fprintf('  Center-frame forward consistency RMS: %.3g\n',centerRelative);

        seqOptArgs={xSeq,ySeq,sGrid,opticalDepth, ...
            S.opticalIndex,S.opticalSequenceRayOversample};
        IdirSeq=cell(1,nF); IrefSeq=cell(1,nF);
        validSeq=nan(nF,2);capSeq=nan(nF,2);
        seqErr=nan(nF,2);seqContrast=nan(nF,2);
        for jf=1:nF
            if S.opticalSequenceShowDirect
                [I1,f1]=rayTraceImage(reshape(zSeqD(:,jf),size(Xsq)),seqOptArgs{:});
                if S.opticalSequenceMatchMean
                    I1=matchMean(I1,Iideal,centralMask);
                end
                IdirSeq{jf}=I1;
                validSeq(jf,1)=f1.valid;capSeq(jf,1)=f1.captured;
                [seqErr(jf,1),seqContrast(jf,1)]=imageErrors(I1,Iideal,centralMask);
            end
            if S.opticalSequenceShowReflected
                if ~S.enableReflections || S.reflectivity==0
                    zUse=zSeqD(:,jf);
                else
                    zUse=zSeqR(:,jf);
                end
                [I2,f2]=rayTraceImage(reshape(zUse,size(Xsq)),seqOptArgs{:});
                if S.opticalSequenceMatchMean
                    I2=matchMean(I2,Iideal,centralMask);
                end
                IrefSeq{jf}=I2;
                validSeq(jf,2)=f2.valid;capSeq(jf,2)=f2.captured;
                [seqErr(jf,2),seqContrast(jf,2)]=imageErrors(I2,Iideal,centralMask);
            end
            fprintf('    Optical frame %d/%d (t-t*=%.4g s) rendered.\n', ...
                jf,nF,tSeq(jf)-out.tTarget);
        end
        seq=struct('times',tSeq,'dt',dtSeq,'direct',{IdirSeq},'reflected',{IrefSeq}, ...
            'validFraction',validSeq,'capturedFraction',capSeq, ...
            'relativeRMS',seqErr,'contrastRMS',seqContrast, ...
            'centerForwardConsistency',centerRelative, ...
            'previewGridStride',stride,'rayOversample',S.opticalSequenceRayOversample, ...
            'matchMean',S.opticalSequenceMatchMean,'centerTime',out.tTarget);
    end

    optics=struct('sGrid',sGrid,'ideal',Iideal,'direct',Idirect, ...
        'reflected',Ireflect,'meanFactorDirect',facD,'meanFactorReflected',facR, ...
        'relativeRMSEDirect',intErrD,'relativeRMSEReflected',intErrR, ...
        'contrastRMSEDirect',contrastErrD,'contrastRMSEReflected',contrastErrR, ...
        'validFraction',[f0.valid,fd.valid,fr.valid], ...
        'capturedFraction',[f0.captured,fd.captured,fr.captured], ...
        'sequence',seq);
    if S.plotResults
        figure('Name','Figure 9 - optical screen validation','Color','w');
        tiledlayout(2,3,'Padding','compact','TileSpacing','compact');
        vals={Iideal,Idirect,Ireflect,zeros(size(Iideal)),Idirect-Iideal,Ireflect-Iideal};
        titles={'Ideal target-surface caustic','Array (no reflection)', ...
            'Array (+ first reflection)','Reference difference (zero)', ...
            'No-reflection minus ideal','With-reflection minus ideal'};
        cmin=min(Iideal(:)); cmax=max(Iideal(:));
        if cmax<=cmin,cmax=cmin+eps;end
        for ip=1:6
            ax=nexttile;
            imagesc(ax,sGrid*1e3,sGrid*1e3,vals{ip});
            axis(ax,'image');set(ax,'YDir','normal');colorbar(ax);
            if ip<=3,caxis(ax,[cmin cmax]);colormap(ax,gray(256));end
            title(ax,titles{ip});xlabel(ax,'u (mm)');ylabel(ax,'v (mm)');
        end

        if S.opticalSequence && ~isempty(optics.sequence)
            tSeq=optics.sequence.times;
            IdirSeq=optics.sequence.direct;
            IrefSeq=optics.sequence.reflected;
            nF=numel(tSeq);
            % Each image gets a reasonable plot size (not 13 tiny columns).
            nCols=min(5,nF);
            nGridRows=ceil(nF/nCols);
            stack={};
            if S.opticalSequenceShowDirect,stack=[stack,IdirSeq];end
            if S.opticalSequenceShowReflected,stack=[stack,IrefSeq];end
            % One robust, SHARED scale across all frames: avoids a few
            % exceptionally bright pixels darkening the whole timeline.
            seqCeil=sharedSequenceCeiling(stack,S.opticalSequenceDisplayPercentile);
            fprintf('  Figure 9b display: percentile %.3g%% -> grayscale ceiling %.6g; gamma %.3g\n', ...
                S.opticalSequenceDisplayPercentile,seqCeil,S.opticalSequenceDisplayGamma);
            labelTypes={}; datasets={}; suffixes={};
            if S.opticalSequenceShowDirect
                labelTypes{end+1}='Direct'; datasets{end+1}=IdirSeq;
                suffixes{end+1}='direct';
            end
            if S.opticalSequenceShowReflected
                labelTypes{end+1}='With first reflection'; datasets{end+1}=IrefSeq;
                suffixes{end+1}='reflected';
            end
            for it=1:numel(datasets)
                figure('Name',['Figure 9b - caustic timeline: ' labelTypes{it}], ...
                    'Color','w','Position',[80 80 1350 780]);
                tiledlayout(nGridRows,nCols,'Padding','compact','TileSpacing','compact');
                imgs=datasets{it};
                for jf=1:nF
                    ax=nexttile;
                    shown=displaySequenceFrame(imgs{jf},seqCeil,S.opticalSequenceDisplayGamma);
                    imagesc(ax,sGrid*1e3,sGrid*1e3,shown);
                    axis(ax,'image');set(ax,'YDir','normal');
                    caxis(ax,[0 1]);colormap(ax,gray(256));
                    title(ax,sprintf('t_* %+0.4f s',tSeq(jf)-out.tTarget));
                    if mod(jf-1,nCols)==0,ylabel(ax,'v (mm)');end
                    if jf>nF-nCols,xlabel(ax,'u (mm)');end
                    set(ax,'FontSize',9);
                end
                sgtitle(sprintf('%s: Snell caustic evolution around t_* (step %.4g s)', ...
                    labelTypes{it},optics.sequence.dt));

                % GIF uses exactly the cached intensity frames. A single
                % lightweight axes is redrawn; no ray tracing is repeated.
                if S.opticalSequenceSaveGIF
                    if numel(datasets)==1
                        gifName=S.opticalSequenceGIFFile;
                    else
                        [folder,base,~]=fileparts(S.opticalSequenceGIFFile);
                        gifName=fullfile(folder,[base '_' suffixes{it} '.gif']);
                    end
                    exportSequenceGIF(imgs,tSeq,out.tTarget,seqCeil, ...
                        S.opticalSequenceDisplayGamma,gifName, ...
                        S.opticalSequenceGIFDelay_s,round(S.opticalSequenceGIFScale), ...
                        labelTypes{it});
                    fprintf('  GIF saved: %s\n',gifName);
                end
            end
        end
    end
end

%% ---------------- OPTIONAL CROSS-RUN GEOMETRY COMPARISON ----------------
comparison=struct([]);
if ~isempty(S.compareFiles)
    fprintf('\nSTAGE 5 | comparison across separately saved Stage 3-4 cases\n');
    files=[{S.inputFile},S.compareFiles];
    summaryNames=cell(numel(files),1);directErrors=nan(numel(files),1);
    reflectionErrors=nan(numel(files),1);nElements=zeros(numel(files),1);
    for ic=1:numel(files)
        T=load(files{ic},'out');C=T.out;
        assert(isequal(size(C.etaFull),size(out.etaFull)) && ...
            max(abs(C.x(:)-x(:)))<1e-9 && max(abs(C.y(:)-y(:)))<1e-9, ...
            'All comparison cases must share the same target ROI');
        zRefl=zeros(size(C.etaForward));
        rramp=C.P.riseCycles*2*pi./C.omega;
        th=C.P.tankHalfSize*C.P.lengthScale;
        if S.enableReflections && S.reflectivity~=0
        for iw=1:4
            Ev=reflectElements(C.E,th,iw);
            zR=reflectedField(roiPts,C.tTarget,Ev,C.Q,C.k, ...
                C.omega,C.cg,C.tStart,C.tEnd,rramp,C.tTarget, ...
                C.P.waterDepth*C.P.lengthScale);
            zRefl=zRefl+reshape(S.reflectivity*zR,size(zRefl));
        end
        end
        summaryNames{ic}=files{ic};
        directErrors(ic)=relRMS(C.etaForward,C.etaFull);
        reflectionErrors(ic)=relRMS(C.etaForward+zRefl,C.etaFull);
        nElements(ic)=size(C.E,1);
        fprintf('  %s | N=%d | direct %.4g | reflection %.4g\n', ...
            files{ic},nElements(ic),directErrors(ic),reflectionErrors(ic));
    end
    comparison=struct('files',{summaryNames},'elements',nElements, ...
        'directError',directErrors,'reflectedError',reflectionErrors);
    if S.plotResults
        figure('Name','Array configuration comparison','Color','w');
        bar([directErrors,reflectionErrors]);grid on;
        xticks(1:numel(files));xticklabels(summaryNames);xtickangle(20);
        ylabel('Relative height RMS');legend('Direct','With reflection','Location','best');
    end
end

results=struct('settings',S,'inputFile',S.inputFile,'x',x,'y',y, ...
    'target',out.etaFull,'etaDirect',etaDirect, ...
    'etaFirstReflection',etaRef,'etaTotal',etaWithReflection, ...
    'directHeightError',errDirect,'totalHeightError',errReflection, ...
    'reflectionRelativeMagnitude',reflectionNorm, ...
    'gradientDirect',gradDirect,'gradientTotal',gradWithRef, ...
    'laplacianDirect',curvDirect,'laplacianTotal',curvWithRef, ...
    'wallContribution',wallEnergy,'wallArrivalProxy',arrivals, ...
    'optics',optics,'comparison',comparison);
if S.saveResults
    save(S.outputFile,'results','-v7.3');
    fprintf('Saved Stage 5-6 results to %s\n',S.outputFile);
end

%% ---------------- LOCAL FUNCTIONS --------------------------------------
function Eimage=reflectElements(E,half,whichWall)
    Eimage=E;
    switch whichWall
        case 1 % x=-half(1)
            Eimage(:,1)=-2*half(1)-E(:,1);
            Eimage(:,3)=-E(:,3);
        case 2 % x=+half(1)
            Eimage(:,1)=2*half(1)-E(:,1);
            Eimage(:,3)=-E(:,3);
        case 3 % y=-half(2)
            Eimage(:,2)=-2*half(2)-E(:,2);
            Eimage(:,4)=-E(:,4);
        case 4 % y=+half(2)
            Eimage(:,2)=2*half(2)-E(:,2);
            Eimage(:,4)=-E(:,4);
        otherwise
            error('wall ID must be 1..4');
    end
end
function [z,tMin,tMax]=reflectedField(pts,t,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget,depth)
    % Four walls handled separately; one mirror of ALL active source elements.
    z=forwardField(pts,t,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget,depth);
    % proxy bounds over active elements and centre/ROI vertices only
    active=any(Q~=0,2);
    if any(active)
        minD=Inf;maxD=0;
        corners=[min(pts(:,1)) min(pts(:,2));max(pts(:,1)) min(pts(:,2)); ...
            min(pts(:,1)) max(pts(:,2));max(pts(:,1)) max(pts(:,2))];
        for ip=1:size(corners,1)
            rr=hypot(E(active,1)-corners(ip,1),E(active,2)-corners(ip,2));
            minD=min(minD,min(rr));maxD=max(maxD,max(rr));
        end
        tMin=minD/max(cg);tMax=maxD/min(cg);
    else
        tMin=NaN;tMax=NaN;
    end
end
function [I,info]=rayTraceImage(h,x,y,sGrid,H,n2,oversample)
    % Rays from air along -z through surface z=h, screen z=-H.
    % Reflectivity / Fresnel losses deliberately neglected.
    [ny,nx]=size(h);
    assert(numel(x)==nx && numel(y)==ny);
    dx=mean(diff(x));dy=mean(diff(y));
    [hx,hy]=gradient(h,dx,dy);
    % Dense samples inside interpolation domain, avoiding any extrapolation.
    NrX=max(2,nx*oversample);NrY=max(2,ny*oversample);
    xr=linspace(x(1),x(end),NrX);
    yr=linspace(y(1),y(end),NrY);
    [XR,YR]=meshgrid(xr,yr);
    hr=interp2(x,y,h,XR,YR,'linear');
    px=interp2(x,y,hx,XR,YR,'linear');
    py=interp2(x,y,hy,XR,YR,'linear');
    nn=sqrt(1+px.^2+py.^2);
    nxv=-px./nn;nyv=-py./nn;nzv=1./nn;
    mu=1/n2;
    cosI=nzv;
    sin2T=mu^2*(1-cosI.^2);
    cosT=sqrt(max(0,1-sin2T));
    coef=mu*cosI-cosT;
    dirX=coef.*nxv;dirY=coef.*nyv;dirZ=-mu+coef.*nzv;
    t=(-H-hr)./dirZ;
    valid=(sin2T<=1)&isfinite(t)&(t>0)&(dirZ<0);
    hitX=XR+t.*dirX;hitY=YR+t.*dirY;
    % Bilinear splatting conserves source sample power into the pixel grid.
    N=numel(sGrid);ds=sGrid(2)-sGrid(1);
    fx=(hitX-sGrid(1))/ds+1;fy=(hitY-sGrid(1))/ds+1;
    ix=floor(fx);iy=floor(fy);
    good=valid&ix>=1&ix<N&iy>=1&iy<N&isfinite(fx)&isfinite(fy);
    ax=fx(good)-ix(good);ay=fy(good)-iy(good);
    ix=ix(good);iy=iy(good);
    % Constant incident irradiance: all area samples carry equal power.
    dA=(xr(2)-xr(1))*(yr(2)-yr(1));
    ind00=sub2ind([N,N],iy,ix);
    ind10=sub2ind([N,N],iy,ix+1);
    ind01=sub2ind([N,N],iy+1,ix);
    ind11=sub2ind([N,N],iy+1,ix+1);
    energy=accumarray([ind00;ind10;ind01;ind11], ...
        dA*[(1-ax).*(1-ay);ax.*(1-ay);(1-ax).*ay;ax.*ay], ...
        [N*N,1],@sum,0);
    I=reshape(energy,N,N)/(ds*ds);
    info=struct('valid',mean(valid(:)), ...
        'captured',nnz(good)/max(nnz(valid),1));
end
function [I,scale]=matchMean(I,ref,mask)
    scale=mean(ref(mask))/max(mean(I(mask)),eps);
    I=I*scale;
end
function [err,contrastErr]=imageErrors(I,ref,mask)
    v=I(mask);r=ref(mask);
    err=norm(v-r)/max(norm(r),eps);
    contrastErr=norm(v-r)/max(norm(r-mean(r)),eps);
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
function fields=forwardFieldManyCached(pts,times,E,Q,k,w,cg,tStart,tEnd,ramp,tTarget,depth,chunkSize)
    % Calculate multiple times with identical physics as forwardField().
    % Hankel / geometry evaluated once per (mode, point chunk, geometry).
    % Only the cheap group-delay gate and harmonic time phase change per frame.
    % No full Npoints x Nelements x Nmodes cache: memory stays bounded.
    nPts=size(pts,1);nFrames=numel(times);
    fields=zeros(nPts,nFrames);
    chunkSize=max(1,round(chunkSize));
    for m=1:numel(k)
        active=find(Q(:,m)~=0);
        if isempty(active),continue;end
        q=Q(active,m);
        phase=exp(-1i*w(m)*(times(:)'-tTarget));
        for i0=1:chunkSize:nPts
            ids=i0:min(i0+chunkSize-1,nPts);
            [D,rr]=elementGreen(pts(ids,:),E(active,:),k(m),depth);
            % Multiply Q now to avoid repeating the same complex multiplication.
            Dq=D.*(q(:).');
            for jf=1:nFrames
                delayed=times(jf)-rr/cg(m);
                gate=raisedGate(delayed,tStart(m),tEnd(m),ramp(m));
                amp=sum(Dq.*gate,2);
                fields(ids,jf)=fields(ids,jf)+real(amp*phase(jf));
            end
        end
    end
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

function ceiling=sharedSequenceCeiling(images,percentile)
    % Subsample all rendered intensities to limit memory. Same single
    % intensity ceiling for every frame, preserving inter-frame contrast.
    pooled=[];
    for ii=1:numel(images)
        a=images{ii};
        if isempty(a),continue;end
        a=a(:);
        stride=max(1,ceil(numel(a)/25000));
        pooled=[pooled; a(1:stride:end)]; %#ok<AGROW>
    end
    pooled=pooled(isfinite(pooled)&pooled>=0);
    if isempty(pooled), ceiling=1;return;end
    pooled=sort(pooled);
    pos=max(1,min(numel(pooled),ceil(percentile/100*numel(pooled))));
    ceiling=pooled(pos);
    if ~(ceiling>0),ceiling=max(pooled);end
    if ~(ceiling>0),ceiling=1;end
end
function image=displaySequenceFrame(I,ceiling,gamma)
    % DISPLAY ONLY: keep raw intensities in results.optics.sequence.
    % Common clipping threshold and gamma for all frames.
    image=max(0,min(double(I)/ceiling,1)).^gamma;
end
function exportSequenceGIF(images,times,tstar,ceiling,gamma,filename,delay,scale,label)
    % Export from already computed Snell frames. No water-wave computation.
    % uint8 indexed grayscale GIF; title is part of the figure capture.
    f=figure('Name',['GIF export - ' label],'Color','w', ...
        'Position',[120 120 520 570]);
    ax=axes('Parent',f,'Units','normalized','Position',[0.08 0.08 0.84 0.84]);
    hIm=imagesc(ax,displaySequenceFrame(images{1},ceiling,gamma),[0 1]);
    axis(ax,'image');axis(ax,'off');colormap(ax,gray(256));
    for ii=1:numel(images)
        set(hIm,'CData',displaySequenceFrame(images{ii},ceiling,gamma));
        title(ax,sprintf('%s | t - t_* = %+0.4f s',label,times(ii)-tstar), ...
            'Interpreter','none','FontSize',12,'FontWeight','bold');
        drawnow;
        frame=getframe(f);
        rgb=frame.cdata;
        % MATLAB built-in grayscale conversion without extra toolboxes.
        lum=uint8(round(0.2989*double(rgb(:,:,1)) + ...
            0.5870*double(rgb(:,:,2)) + 0.1140*double(rgb(:,:,3))));
        if scale>1
            lum=kron(lum,ones(scale,'uint8'));
        end
        if ii==1
            imwrite(lum,gray(256),filename,'gif','LoopCount',Inf,'DelayTime',delay);
        else
            imwrite(lum,gray(256),filename,'gif','WriteMode','append','DelayTime',delay);
        end
    end
    close(f);
end
