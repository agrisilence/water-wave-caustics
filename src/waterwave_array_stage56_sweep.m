%% OPTIONAL Stage 5 array comparison: independent re-optimization per configuration
% Requires waterwave_array_stage34_case.m in same directory.
% Each case recomputes its own element geometry, drives and forward water.
% Then copy the generated filenames to S.compareFiles in stage56.m.
clear; close all; clc;

% Change these settings for a target from Stage 1:
inputMode='demo'; % 'demo' or 'fft'
inputFile='stage12_fft_results.mat';
demo='single';
maxModes=12;

names={'triangle36','square36','triangle72','triangleWide'};
geoms={'triangle','square','triangle','triangle'};
counts=[36 36 72 36];
guards=[0.025 0.025 0.025 0.075];  % m, before length scaling

Ncase=numel(names);
directErr=nan(Ncase,1);nElements=zeros(Ncase,1);
maxStroke=nan(Ncase,1); files=cell(Ncase,1);
for ic=1:Ncase
    C=struct();
    C.inputMode=inputMode; C.inputFile=inputFile; C.demo=demo;
    C.maxModes=maxModes;
    C.geometry=geoms{ic};
    C.elementsPerSide=counts(ic);
    C.apertureGuard=guards(ic);
    C.driveStrategy='independent';
    C.showStagePlots=false;
    C.showPistonAnimation=false;
    C.savePistonAnimation=false;
    C.saveAnimation=false;
    C.showDriveSignals=false;
    C.outputFile=['stage34_',names{ic},'.mat'];
    fprintf('\n===== CASE %d/%d: %s =====\n',ic,Ncase,names{ic});
    o=waterwave_array_stage34_case(C);
    directErr(ic)=o.fullTargetError;
    nElements(ic)=size(o.E,1);
    maxStroke(ic)=max(abs(o.q(:)))*1e3;
    files{ic}=C.outputFile;
end
fprintf('\nConfiguration comparison (direct waves, without wall reflection):\n');
for ic=1:Ncase
    fprintf('  %-15s elements=%4d | height RMS=%9.5g | max stroke=%8.4g mm\n', ...
        names{ic},nElements(ic),directErr(ic),maxStroke(ic));
end
figure('Name','Array design comparison','Color','w');
tiledlayout(1,2);
nexttile;bar(directErr);grid on;ylabel('Direct-wave relative height RMS');
xticks(1:Ncase);xticklabels(names);xtickangle(20);
nexttile;bar(maxStroke);grid on;ylabel('Maximum piston displacement (mm)');
xticks(1:Ncase);xticklabels(names);xtickangle(20);
save('stage56_sweep_results.mat','names','files','directErr','maxStroke','nElements');
fprintf('Saved stage56_sweep_results.mat. For reflected comparisons, set\n');
fprintf('  S.inputFile = ''%s'';\n',files{1});
fprintf('  S.compareFiles = {');
for ic=2:Ncase
    fprintf('''%s''',files{ic});
    if ic<Ncase,fprintf(',');end
end
fprintf('};\n');
