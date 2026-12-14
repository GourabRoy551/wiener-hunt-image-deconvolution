%LAB1_MAIN Reproduce Q3-Q8 of the image Wiener-Hunt practical from scratch.
% Run: matlab -batch "run('Lab1/code/lab1_main.m')" from workspace root.
% All numerical tables and PNG figures are regenerated; supplied files untouched.
clear; close all; clc;
codeDir = fileparts(mfilename('fullpath'));
labDir = fileparts(codeDir); rootDir = fileparts(labDir);
addpath(codeDir,fullfile(rootDir,'Enseigne','Deconv'));
figDir = fullfile(labDir,'figures'); resDir = fullfile(labDir,'results');
if ~exist(figDir,'dir'), mkdir(figDir); end
if ~exist(resDir,'dir'), mkdir(resDir); end
set(groot,'defaultFigureVisible','off','defaultAxesFontSize',11);
diary(fullfile(resDir,'matlab_run.log'));
muGrid = logspace(-10,10,201); % Includes 1 and spans twenty decades.
muDisplay = [1e-6 1e-4 1e-3 1e-2 1e-1 1 100 1e4];
empiricalMu = [0.03 0.01]; % Visual choices; deliberately separate from Q8 grid.
names = {'DataOne','DataTwo'}; allResults = struct();
optimalRows = {}; summaryRows = {};
for k = 1:2
    name = names{k}; S = load(fullfile(rootDir,'Enseigne','Deconv',[name '.mat']));
    y = S.Data; truth = S.TrueImage; h = S.IR; N = size(y,1);
    nu = (-N/2:N/2-1)/N; mid = N/2+1;
    H = MyFFT2RI(h,N); Y = MyFFT2(y); T = MyFFT2(truth);
    lim = [min(truth(:)) max(truth(:))];
    f = newfig([1100 470]); tiledlayout(1,2);
    nexttile; spatial(truth,'Ground truth',lim); nexttile; spatial(y,[name ': observed'],lim);
    savefigpng(f,figDir,['Q3_' name '_images']);
    f = newfig([1100 470]); tiledlayout(1,2);
    nexttile; spectral(abs(Y),nu,'Observed |Y| (linear)');
    nexttile; spectral(log10(abs(Y)+eps),nu,'Observed log_{10}(|Y|+eps)');
    savefigpng(f,figDir,['Q3_' name '_spectra']);
    f = newfig([1100 850]); tiledlayout(2,2);
    nexttile; imagesc(-3:3,-3:3,h); axis square; colorbar; colormap gray;
    clim([0 max(h(:))]);
    xlabel('Column offset (pixels)'); ylabel('Row offset (pixels)'); title([name ': PSF']);
    nexttile; plot(-3:3,h(4,:),'-o',-3:3,h(:,4),'--s'); grid on;
    ylim([0 max(h(:))*1.15]);
    xlabel('Offset (pixels)'); ylabel('Impulse response'); title('Central PSF profiles'); legend('Row','Column');
    nexttile; spectral(abs(H),nu,'Transfer magnitude |H|');
    nexttile; semilogy(nu,abs(H(mid,:))+eps,nu,abs(H(:,mid))+eps,'--'); grid on;
    xlabel('Normalised frequency (cycles/pixel)'); ylabel('|H| (log axis)');
    title('Central transfer cuts'); legend('Horizontal','Vertical');
    savefigpng(f,figDir,['Q4_' name '_PSF_transfer']);
    prediction = real(MyIFFT2(H.*T)); residual = y-prediction;
    % Independent circular spatial convolution detects phase/scaling mistakes.
    direct = zeros(N);
    for r=-3:3
        for c=-3:3
            direct = direct+h(r+4,c+4)*circshift(truth,[r c]);
        end
    end
    fftRoundtrip = norm(real(MyIFFT2(T))-truth,'fro')/norm(truth,'fro');
    convolutionCheck = norm(prediction-direct,'fro')/norm(direct,'fro');
    assert(fftRoundtrip<1e-12 && convolutionCheck<1e-12,'FFT convention failure.');
    [inverse,G0] = deconvWH(y,h,0);
    assert(all(isfinite(inverse(:))),'Nonfinite inverse image.');
    f = newfig([1500 470]); tiledlayout(1,3);
    nexttile; spatial(inverse,'Inverse: common truth range',lim);
    nexttile; spatial(inverse,'Inverse: automatic range',[]);
    nexttile; spectral(log10(abs(MyFFT2(inverse))+eps),nu,'Inverse log spectrum');
    savefigpng(f,figDir,['Q6_' name '_inverse']);
    f = newfig([1600 850]); tiledlayout(2,4,'TileSpacing','compact');
    fg = newfig([1600 850]); tiledlayout(2,4,'TileSpacing','compact');
    for j=1:numel(muDisplay)
        [x,G] = deconvWH(y,h,muDisplay(j));
        figure(f); nexttile; spatial(x,sprintf('mu = %.0e',muDisplay(j)),lim);
        figure(fg); nexttile; semilogy(nu,abs(G(mid,:))+eps); grid on;
        xlabel('Frequency (cycles/pixel)'); ylabel('|G|'); title(sprintf('mu = %.0e',muDisplay(j)));
    end
    savefigpng(f,figDir,['Q7_' name '_montage']);
    savefigpng(fg,figDir,['Q7_' name '_gain_cuts']);
    chosen = deconvWH(y,h,empiricalMu(k));
    f = newfig([1500 470]); tiledlayout(1,3);
    nexttile; spatial(truth,'Ground truth',lim); nexttile; spatial(y,'Observed',lim);
    nexttile; spatial(chosen,sprintf('Visual choice: mu = %.3g',empiricalMu(k)),lim);
    savefigpng(f,figDir,['Q7_' name '_chosen']);
    distances = zeros(numel(muGrid),3);
    for j=1:numel(muGrid)
        x = deconvWH(y,h,muGrid(j)); distances(j,:) = errors3(x,truth);
    end
    [minima,idx] = min(distances,[],1); bestMu = muGrid(idx);
    empiricalDistances = errors3(chosen,truth);
    f = newfig([1200 470]); tiledlayout(1,3);
    labels = {'Delta_2 (squared)','Delta_1','Delta_{infinity}'};
    for j=1:3
        nexttile; loglog(muGrid,distances(:,j),'LineWidth',1.3); hold on;
        plot(bestMu(j),minima(j),'ro','MarkerFaceColor','r'); xline(empiricalMu(k),'--'); grid on;
        xlabel('mu (dimensionless)'); ylabel(labels{j}); title([name ': ' labels{j}]);
        legend('Distance','Grid minimum','Visual mu','Location','best');
        optimalRows(end+1,:) = {name,labels{j},bestMu(j),minima(j)};
    end
    savefigpng(f,figDir,['Q8_' name '_distances']);
    f = newfig([1600 470]); tiledlayout(1,4,'TileSpacing','compact');
    nexttile; spatial(truth,'Ground truth',lim);
    for j=1:3
        nexttile; spatial(deconvWH(y,h,bestMu(j)),sprintf('%s: mu %.3g',labels{j},bestMu(j)),lim);
    end
    savefigpng(f,figDir,['Q8_' name '_optimal_images']);
    high = hypot(repmat(nu,N,1),repmat(nu',1,N))>0.4;
    % Mean-preserving limiting image: gradient penalty vanishes only at DC.
    constantLimit = mean(y(:))/sum(h(:))*ones(N);
    dcGain = sum(h(:)); minH = min(abs(H(:))); maxGain = max(abs(G0(:)));
    % Width: first nonnegative central bin below half-amplitude.
    cut = abs(H(mid,mid:end)); halfIndex = find(cut<=0.5*dcGain,1);
    if isempty(halfIndex), halfWidth=NaN; else, halfWidth=nu(mid+halfIndex-1); end
    zeroBins = sum(abs(H(:))<=eps(max(abs(H(:)))));
    result = struct('name',name,'dcGain',dcGain,'minH',minH,'maxInverseGain',maxGain, ...
        'zeroBins',zeroBins,'halfAmplitudeFrequency',halfWidth, ...
        'residualNorm',norm(residual,'fro'),'residualRMS',sqrt(mean(residual(:).^2)), ...
        'residualMean',mean(residual(:)),'fftRoundtrip',fftRoundtrip,'convolutionCheck',convolutionCheck, ...
        'observedDistances',errors3(y,truth),'inverseDistances',errors3(inverse,truth), ...
        'empiricalMu',empiricalMu(k),'empiricalDistances',empiricalDistances, ...
        'bestMu',bestMu,'minima',minima,'limitDistances',errors3(constantLimit,truth), ...
        'meanTrue',mean(truth(:)),'meanObserved',mean(y(:)), ...
        'medianHighSpectrum',median(abs(Y(high))),'muGrid',muGrid,'distances',distances);
    allResults.(name) = result;
    summaryRows(end+1,:) = {name,dcGain,minH,maxGain,result.residualNorm,result.residualRMS,empiricalMu(k)};
    writetable(array2table([muGrid' distances],'VariableNames',{'mu','Delta2','Delta1','DeltaInf'}), ...
        fullfile(resDir,[name '_distance_curves.csv']));
    save(fullfile(resDir,[name '_restorations.mat']),'truth','y','h','H','prediction','residual','inverse','chosen','result');
    fprintf('%s: visual mu=%g, best mu=[%g %g %g], noise RMS=%g\n',name,empiricalMu(k),bestMu,result.residualRMS);
end
writetable(cell2table(optimalRows,'VariableNames',{'Dataset','Criterion','OptimalMu','MinimumDistance'}),fullfile(resDir,'optimal_parameters.csv'));
writetable(cell2table(summaryRows,'VariableNames',{'Dataset','DCGain','MinimumAbsH','MaxInverseGain','ResidualNorm','ResidualRMS','VisualMu'}),fullfile(resDir,'summary.csv'));
save(fullfile(resDir,'lab1_results.mat'),'allResults','muGrid','muDisplay','empiricalMu');
fid=fopen(fullfile(resDir,'metrics.json'),'w'); fprintf(fid,'%s',jsonencode(allResults,PrettyPrint=true)); fclose(fid);
% Additional meaningful function checks: noiseless reconstruction and alternative penalty.
S=load(fullfile(rootDir,'Enseigne','Deconv','DataOne.mat'));
clean=real(MyIFFT2(MyFFT2RI(S.IR,256).*MyFFT2(S.TrueImage)));
assert(norm(deconvWH(clean,S.IR,0)-S.TrueImage,'fro')/norm(S.TrueImage,'fro')<1e-11);
lap=deconvWH(S.Data,S.IR,0.01,'laplacian'); assert(all(isfinite(lap(:))));
fprintf('PASS: FFT round trips, spatial convolution, noiseless inverse, finite outputs, Laplacian.\n');
diary off;
% Publishing uses only measured results; Python/Pandoc are optional readers.
[reportStatus,reportMessage]=system(sprintf('python "%s"',fullfile(codeDir,'build_report.py')));
fprintf('%s',reportMessage);
if reportStatus~=0, warning('Report build failed; inspect Python/Pandoc diagnostics.'); end

function f=newfig(sz)
% Fixed export dimensions keep all report figures legible.
f=figure('Color','w','Theme','light','Position',[30 30 sz]);
end
function spatial(x,label,limits)
% Common limits expose noise and prevent autoscaling from hiding smoothing.
imagesc(x); if ~isempty(limits), clim(limits); end
axis square; colormap gray; colorbar; title(label);
xlabel('Column (pixels)'); ylabel('Row (pixels)');
end
function spectral(z,nu,label)
% Zero frequency is at the centre; row frequency increases downward.
imagesc(nu,nu,z); axis square; colormap gray; colorbar; title(label);
xlabel('nu_x (cycles/pixel)'); ylabel('nu_y (cycles/pixel)');
end
function savefigpng(f,folder,name)
% Saving the entire figure includes all labels and colour scales.
exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',160); close(f);
end
function d=errors3(x,t)
% PDF page 6: vectorised pixel norms, NOT MATLAB matrix induced norms.
e=x(:)-t(:); v=t(:);
d=[sum(e.^2)/sum(v.^2), sum(abs(e))/sum(abs(v)), max(abs(e))/max(abs(v))];
end
