%% VERIFY FIXED-PHASE STEERING AGAINST THE STAGE 3-4 GREEN KERNEL
% Standalone script: MATLAB R2019b+; no toolboxes or saved MAT files needed.
% It faithfully reuses the elementGreen spatial kernel from
% waterwave_array_stage34_piston_viz_fixed.m, for a straight line at x=0.
%
% TEST A (sampling): fixed aperture L, increase number of elements N.
% TEST B (aperture): fixed pitch ds, increase aperture L and thus N.
%
% The infinite-line solution of this precise outgoing normal-dipole kernel is
%     integral K(x,y-s) exp(1i*ky*s) ds
%       = 0.5 * exp(1i*(kx*x+ky*y))   (x>0, kx>0),
% where K=(1i*k/4)*H_1^(1)(k*r)*x/r and kx=sqrt(k^2-ky^2).
% A finite-width piston coefficient F and coverage fraction f multiply
% the limiting field by F*f, so use Q0=2*A/(F*f).
%
% IMPORTANT: Only the SPATIAL monochromatic kernel is tested. This removes
% temporal gating/group-delay, triangle side selection, and multiwave effects.
% It is an internal self-consistency check, NOT a Navier-Stokes simulation.
clear; close all; clc;

%% User settings
P.A = 0.18e-3;                 % target free-surface amplitude [m]
P.kx = 2*pi*4/0.100;          % [rad/m] matches single demo
P.ky = 2*pi*2/0.100;          % [rad/m]
P.depth = 0.060;              % [m]
P.fillFraction = 0.85;        % matches Stage 3-4 elementWidthFraction
P.usePistonGain = true;       % matches elementGreen
P.useElementSinc = true;      % matches elementGreen
P.roiX = [0.080,0.160];      % region x>0 behind an x=0 array
P.roiY = [-0.035,0.035];
P.roiGridN = 31;              % 31 x 31 sampling points
P.fixedLength = 0.240;       % TEST A: aperture [m]
P.countsAtFixedLength = [24 48 96 192 384 768];
P.fixedPitch = 0.0025;       % TEST B: pitch [m]
P.lengthsAtFixedPitch = [0.12 0.24 0.48 0.96 1.92];
P.quadratureCount = 3600;     % dense midpoint integration for finite L
P.makeFigures = true;
P.saveResults = true;

k = hypot(P.kx,P.ky);
assert(P.kx>0 && abs(P.ky)<k && P.fillFraction>0 && P.fillFraction<=1);
kd=k*P.depth;
if P.usePistonGain
    if kd>25
        piston = 2;
    else
        piston = 4*sinh(kd)^2/(sinh(2*kd)+2*kd);
    end
else
    piston = 1;
end
[X,Y]=meshgrid(linspace(P.roiX(1),P.roiX(2),P.roiGridN), ...
               linspace(P.roiY(1),P.roiY(2),P.roiGridN));
pts=[X(:),Y(:)];
target=P.A*exp(1i*(P.kx*pts(:,1)+P.ky*pts(:,2)));
% Infinite-line prediction for the midpoint-discretized kernel:
Q0=2*P.A/(piston*P.fillFraction); % constant amplitude, phase is exp(i*ky*s)

fprintf('\nFIXED-PHASE GREEN SELF-CONSISTENCY TEST\n');
fprintf('kx=%.6f, ky=%.6f, k=%.6f rad/m | lambda=%.4f mm\n', ...
    P.kx,P.ky,k,2*pi/k*1e3);
fprintf('ROI x=[%.0f,%.0f] mm, y=[%.0f,%.0f] mm, %d x %d points\n', ...
    P.roiX*1e3,P.roiY*1e3,P.roiGridN,P.roiGridN);
fprintf('Piston factor=%.6g | fill fraction=%.3f | ideal Q0=%.6g mm\n', ...
    piston,P.fillFraction,Q0*1e3);
fprintf('Errors use COMPLEX field RMS, stricter than real(t=0) RMS.\n');
fprintf('The calibrated error is after fitting ONE shared complex gain.\n');

%% TEST A: fixed aperture; increase sampling density
NA=P.countsAtFixedLength(:);
errA=zeros(numel(NA),2); fieldA=cell(numel(NA),1);
for ii=1:numel(NA)
    N=NA(ii);
    U=drivenField(pts,P.fixedLength,N,k,P.ky,Q0,piston,P);
    fieldA{ii}=U;
    errA(ii,:)=measureErrors(U,target);
end
% Dense finite-aperture integral, with the same physical aperture:
Uquad=drivenField(pts,P.fixedLength,P.quadratureCount,k,P.ky,Q0,piston,P);
errQuad=measureErrors(Uquad,target);
fprintf('\nTEST A | FIXED aperture L=%.1f mm: N increases, L unchanged\n',P.fixedLength*1e3);
fprintf('%8s %11s %15s %17s\n','N','pitch(mm)','raw error','1-gain error');
for ii=1:numel(NA)
    fprintf('%8d %11.4f %15.6g %17.6g\n',NA(ii), ...
        P.fixedLength/NA(ii)*1e3,errA(ii,1),errA(ii,2));
end
fprintf('Midpoint integral N=%d: raw %.6g | 1-gain %.6g\n', ...
    P.quadratureCount,errQuad(1),errQuad(2));
fprintf('Finest discrete vs dense finite integral (relative complex RMS): %.6g\n', ...
    norm(fieldA{end}-Uquad)/max(norm(Uquad),eps));

%% TEST B: fixed pitch; increase entire aperture length
LB=P.lengthsAtFixedPitch(:);
NB=round(LB/P.fixedPitch);
errB=zeros(numel(LB),2);fieldB=cell(numel(LB),1);
for ii=1:numel(LB)
    N=NB(ii);
    U=drivenField(pts,N*P.fixedPitch,N,k,P.ky,Q0,piston,P);
    fieldB{ii}=U;
    errB(ii,:)=measureErrors(U,target);
end
fprintf('\nTEST B | FIXED pitch ds=%.3f mm: aperture L grows\n',P.fixedPitch*1e3);
fprintf('%11s %8s %15s %17s\n','length(mm)','N','raw error','1-gain error');
for ii=1:numel(LB)
    fprintf('%11.1f %8d %15.6g %17.6g\n', ...
        NB(ii)*P.fixedPitch*1e3,NB(ii),errB(ii,1),errB(ii,2));
end

%% TEST C: isolate finite-aperture integral from time/envelope effects
% Important nuance: increase L with fixed pitch is NOT the mathematically
% exact continuum limit. Both tests together show which effects dominate.
% At sufficiently fine pitch the limiting infinite-aperture result is
% A*exp(i*k.r). Nonmonotonic finite-L errors are possible (interference).

if P.makeFigures
    figure('Name','Green self-test: two different limits','Color','w');
    tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
    nexttile;
    loglog(NA,errA(:,1),'o-','LineWidth',1.7);hold on;
    loglog(NA,errA(:,2),'s-','LineWidth',1.7);
    yline(errQuad(1),'--','Finite-aperture integral (raw)');
    xlabel('Element count N (fixed L)');ylabel('Relative complex RMS');
    title('A: N increases, aperture fixed');legend('Raw fixed-phase','One complex gain','Location','best');grid on;
    nexttile;
    loglog(NB.*P.fixedPitch*1e3,errB(:,1),'o-','LineWidth',1.7);hold on;
    loglog(NB.*P.fixedPitch*1e3,errB(:,2),'s-','LineWidth',1.7);
    xlabel('Aperture length L (mm), pitch fixed');ylabel('Relative complex RMS');
    title('B: aperture expands');legend('Raw fixed-phase','One complex gain','Location','best');grid on;

    % Complex calibration only removes GLOBAL amplitude and phase.
    [~,idx]=min(errB(:,2));
    U=fieldB{idx};
    gain=(U'*target)/max(real(U'*U),eps);
    Ufit=gain*U;
    figure('Name','Green self-test: spatial patterns','Color','w');
    tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
    ax=nexttile;imagesc(P.roiX*1e3,P.roiY*1e3,reshape(real(target)*1e3,size(X)));axis image xy;colorbar;
    title('Ideal plane wave at t=0 (mm)');xlabel('x (mm)');ylabel('y (mm)');
    ax=nexttile;imagesc(P.roiX*1e3,P.roiY*1e3,reshape(real(Ufit)*1e3,size(X)));axis image xy;colorbar;
    title(sprintf('Green array, L=%.0f mm (1-gain)',LB(idx)*1e3));xlabel('x (mm)');ylabel('y (mm)');
    ax=nexttile;imagesc(P.roiX*1e3,P.roiY*1e3,reshape(real(Ufit-target)*1e3,size(X)));axis image xy;colorbar;
    title('Real-part residual (mm)');xlabel('x (mm)');ylabel('y (mm)');
    targetPlot=reshape(real(target),size(X));
    fittedPlot=reshape(real(Ufit),size(X));
    midCol=round(size(X,2)/2);
    yPlot=linspace(P.roiY(1),P.roiY(2),P.roiGridN)*1e3;
    ax=nexttile;plot(yPlot,targetPlot(:,midCol)*1e3,'k-','LineWidth',1.7);hold on;
    plot(yPlot,fittedPlot(:,midCol)*1e3,'r--','LineWidth',1.7);
    grid on;legend('Ideal','Green array');xlabel('y (mm)');ylabel('Water height (mm)');
    title('Cross-section through ROI');
end

% Build a SCALAR struct explicitly. Passing cell arrays directly to
% struct('field', cells) expands into a struct array, which fails when
% fieldA (6 cases) and fieldB (5 cases) have different lengths.
Rtest = struct();
Rtest.P = P;
Rtest.k = k;
Rtest.piston = piston;
Rtest.Q0 = Q0;
Rtest.NA = NA;
Rtest.errA = errA;
Rtest.quadError = errQuad;
Rtest.LB = LB;
Rtest.NB = NB;
Rtest.errB = errB;
Rtest.target = target;
Rtest.fieldA = fieldA;
Rtest.fieldB = fieldB;
Rtest.X = X;
Rtest.Y = Y;
if P.saveResults
    save('verify_fixed_phase_green_results.mat','Rtest');
    fprintf('\nSaved verify_fixed_phase_green_results.mat\n');
end
fprintf('\nInterpretation: fixed-L convergence to a nonzero error means aperture\n');
fprintf('error, not missing elements. Increasing L tests the infinite-line\n');
fprintf('prediction. This script deliberately bypasses temporal envelopes.\n');

%% ---- local functions ---------------------------------------------------
function U=drivenField(pts,L,N,k,ky,Q0,piston,P)
    % Elements centered on [-L/2,L/2], all inward normals (+1,0).
    ds=L/N;
    s=-L/2+((0:N-1)+0.5)*ds;
    width=P.fillFraction*ds;
    q=Q0*exp(1i*ky*s(:));
    U=zeros(size(pts,1),1);
    % Chunk to prevent large temporary Hankel matrices.
    chunk=160;
    for i0=1:chunk:N
        ind=i0:min(i0+chunk-1,N);
        rx=pts(:,1); % source x=0
        ry=pts(:,2)-s(ind);
        r=hypot(rx,ry);
        rSafe=max(r,width/2);
        cosIn=rx./max(r,eps);
        cosIn=max(cosIn,0); % exact matching of the Stage 3-4 clipped kernel
        if P.useElementSinc
            z=0.5*k*width.*sqrt(max(0,1-cosIn.^2));
            sincZ=ones(size(z));mask=abs(z)>1e-10;
            sincZ(mask)=sin(z(mask))./z(mask);
        else
            sincZ=ones(size(r));
        end
        % This line matches elementGreen in Stage 3-4, including
        % k*width, normal cosine, finite-depth piston gain and sinc.
        D=(1i/4)*besselh(1,1,k*rSafe).*(k*width).*piston.*cosIn.*sincZ;
        U=U+D*q(ind);
    end
end
function err=measureErrors(U,target)
    raw=norm(U-target)/max(norm(target),eps);
    gain=(U'*target)/max(real(U'*U),eps);
    corrected=norm(gain*U-target)/max(norm(target),eps);
    err=[raw corrected];
end
