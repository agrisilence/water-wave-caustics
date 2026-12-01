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
clear; close all; clc;

%% ---------------- USER SETTINGS ----------------------------------------
S.inputFile='stage34_results.mat';
S.reflectivity=1.0;               % rigid wall amplitude reflection, 0..1
S.enableReflections=true;          % four walls; one bounce each
S.plotResults=true;
S.showReflectionSnapshots=false; % optional propagation time slices with reflections
S.snapshotGridN=65;
S.snapshotTimeFractions=[0.55 0.8 1.0]; % fractions of t_target
S.optics=true;
S.opticalIndex=1.33;              % refractive index of water
S.screenDepth_m=0.100;            % original-scale distance to screen
S.screenWidth_m=0.100;            % original-scale square screen width
S.screenN=128;
S.rayOversample=5;                 % sampling x/y per original ROI grid cell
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
    optics=struct('sGrid',sGrid,'ideal',Iideal,'direct',Idirect, ...
        'reflected',Ireflect,'meanFactorDirect',facD,'meanFactorReflected',facR, ...
        'relativeRMSEDirect',intErrD,'relativeRMSEReflected',intErrR, ...
        'contrastRMSEDirect',contrastErrD,'contrastRMSEReflected',contrastErrR, ...
        'validFraction',[f0.valid,fd.valid,fr.valid], ...
        'capturedFraction',[f0.captured,fd.captured,fr.captured]);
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
