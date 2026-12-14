function export_report_figures()
%EXPORT_REPORT_FIGURES Scientific figures from the verified MATLAB results.
% This script writes only to report/figures and leaves all lab files intact.
reportDir=fileparts(fileparts(mfilename('fullpath'))); rootDir=fileparts(reportDir);
addpath(fullfile(rootDir,'Enseigne','Deconv'),fullfile(rootDir,'Lab1','code'),fullfile(rootDir,'Lab2','code'));
figDir=fullfile(reportDir,'figures');
set(groot,'defaultFigureVisible','off','defaultAxesFontSize',16.5,'defaultTextFontSize',16.5, ...
    'defaultTextInterpreter','tex','defaultAxesTickLabelInterpreter','tex');
names={'DataOne','DataTwo'}; labels={'Data1','Data2'};
for k=1:2
    S{k}=load(fullfile(rootDir,'Enseigne','Deconv',[names{k} '.mat']));
    G{k}=load(fullfile(rootDir,'Lab2','results',[names{k} '_gradient_gibbs.mat']),'out','stats');
    L{k}=load(fullfile(rootDir,'Lab2','results',[names{k} '_laplacian_gibbs.mat']),'out','stats');
end
n=size(S{1}.Data,1); nu=(-n/2:n/2-1)/n; mid=n/2+1;
lims=[0 max(S{1}.TrueImage,[],'all')];
f=canvas([1550 680]); tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for k=1:2
    Y=MyFFT2(S{k}.Data);
    nexttile; imagePanel(S{k}.Data,[labels{k} ': observation'],lims);
    nexttile; imagePanel(S{k}.TrueImage,'Reference image',lims);
    nexttile; spectrum(abs(Y),nu,'|Y| (unitary FFT)');
    nexttile; spectrum(log10(abs(Y).^2+eps),nu,'log_{10}|Y|^2');
end
saveplot(f,figDir,'observations');

f=canvas([1550 680]); tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for k=1:2
    h=S{k}.IR; H=MyFFT2RI(h,n);
    nexttile; imagesc(-3:3,-3:3,h); axis image; colormap(gca,'gray'); colorbar;
    xlabel('Column offset (pixels)'); ylabel('Row offset (pixels)'); title([labels{k} ': PSF']);
    clim([0 max(h,[],'all')]);
    nexttile; plot(-3:3,h(4,:),'-o','LineWidth',1.2); grid on;
    xlabel('Offset (pixels)'); ylabel('h'); title('Central PSF row'); ylim([0 max(h,[],'all')*1.1]);
    nexttile; spectrum(abs(H),nu,'|H(\nu_x,\nu_y)|');
    nexttile; plot(nu,abs(H(mid,:)),'LineWidth',1.2); grid on;
    xlabel('\nu_x (cycles/pixel), \nu_y=0'); ylabel('|H|'); title('Central transfer-function cut'); ylim([0 1.05]);
end
saveplot(f,figDir,'psfs');

f=canvas([1450 660]); tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for k=1:2
    x=deconvWH(S{k}.Data,S{k}.IR,0);
    nexttile; imagePanel(x,[labels{k} ': inverse, automatic range'],[]);
    nexttile; imagePanel(x,'Inverse, reference display range',lims);
    nexttile; spectrum(log10(abs(MyFFT2(x)).^2+eps),nu,'Inverse log_{10}|X|^2');
end
saveplot(f,figDir,'inverse');

mus=[1e-6 1e-4 1e-2 0.1 1 1e4];
f=canvas([1800 640]); tiledlayout(2,6,'TileSpacing','compact','Padding','compact');
for k=1:2
    for j=1:numel(mus)
        x=deconvWH(S{k}.Data,S{k}.IR,mus(j)); d=pixelDistances(x,S{k}.TrueImage);
        nexttile; imagePanel(x,sprintf('%s, \\mu=%.0e\n\\Delta_2=%.3g',labels{k},mus(j),d(1)),lims,false);
    end
end
saveplot(f,figDir,'mu_sweep');

f=canvas([1450 700]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
mus=[1e-4 1e-2 0.1 1 100]; colors=lines(numel(mus));
for k=1:2
    nexttile; hold on;
    for j=1:numel(mus)
        [~,gain]=deconvWH(S{k}.Data,S{k}.IR,mus(j));
        semilogy(nu,abs(gain(mid,:))+eps,'Color',colors(j,:),'LineWidth',1);
    end
    set(gca,'YScale','log'); grid on; xlabel('\nu_x (cycles/pixel), \nu_y=0'); ylabel('|G_\mu|');
    title([labels{k} ': restoration filter']);
    legend(arrayfun(@(v)sprintf('\\mu=%.0e',v),mus,'UniformOutput',false),'Location','south','FontSize',15);
    nexttile; hold on;
    for j=1:numel(mus)
        x=deconvWH(S{k}.Data,S{k}.IR,mus(j)); X=MyFFT2(x);
        semilogy(nu,abs(X(mid,:))+eps,'Color',colors(j,:),'LineWidth',0.8);
    end
    T=MyFFT2(S{k}.TrueImage); semilogy(nu,abs(T(mid,:))+eps,'k--','LineWidth',1.2);
    set(gca,'YScale','log'); grid on; xlabel('\nu_x (cycles/pixel), \nu_y=0'); ylabel('|X|');
    title('Restored spectra; dashed black: reference');
end
saveplot(f,figDir,'frequency_sweep');

f=canvas([1400 460]); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for k=1:2
    A=readmatrix(fullfile(rootDir,'Lab2','verification','lab1',[names{k} '_recomputed_curves.csv']));
    nexttile; loglog(A(:,1),A(:,2:4),'LineWidth',1.3); hold on; grid on;
    for j=2:4
        [v,i]=min(A(:,j)); plot(A(i,1),v,'ko','MarkerFaceColor','k');
    end
    if k==1, visual=.03; else, visual=.01; end
    xline(visual,'--k','Visual choice'); xlabel('\mu'); ylabel('Relative distance'); title(labels{k});
    legend('\Delta_2','\Delta_1','\Delta_\infty','Location','best');
end
saveplot(f,figDir,'oracle_curves');

M=load(fullfile(rootDir,'Lab2','verification','lab1','lab1_verification.mat'),'audit');
f=canvas([1500 650]); tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for k=1:2
    nexttile; imagePanel(S{k}.TrueImage,[labels{k} ': reference'],lims,false);
    for j=1:3
        mu=M.audit.(names{k}).bestMu(j); x=deconvWH(S{k}.Data,S{k}.IR,mu);
        nexttile; imagePanel(x,sprintf('Criterion %d, \\mu=%.4g',j,mu),lims,false);
    end
end
saveplot(f,figDir,'oracle_images');

f=canvas([1450 600]); tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for k=1:2
    out=G{k}.out;
    for j=1:3
        nexttile; loglog(1:1000,out.chain(:,j),'LineWidth',0.85); hold on; grid on;
        xline(100,'--k'); yline(out.posteriorMeanParameters(j),'--r'); xlabel('Iteration');
        terms={'\gamma_e','\gamma_x','\mu'}; ylabel(terms{j}); title([labels{k} ': ' terms{j}]);
    end
end
saveplot(f,figDir,'gibbs_chains');

f=canvas([1750 660]); tiledlayout(2,5,'TileSpacing','compact','Padding','compact');
for k=1:2
    out=G{k}.out; ims={S{k}.Data,out.imageMean,out.lastSample,S{k}.TrueImage,out.imageStd};
    tags={[labels{k} ': observed'],'Posterior mean','One posterior sample','Reference','Posterior SD'};
    for j=1:5
        nexttile;
        if j<5, imagePanel(ims{j},tags{j},lims,false);
        else, imagesc(ims{j}); axis image off; colorbar; colormap(gca,'parula'); title(tags{j}); end
    end
end
saveplot(f,figDir,'posterior_images');

f=canvas([1500 650]); tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for k=1:2
    nexttile; imagePanel(S{k}.TrueImage,[labels{k} ': reference'],lims,false);
    nexttile; imagePanel(G{k}.out.imageMean,'Gradient posterior mean',lims,false);
    nexttile; imagePanel(L{k}.out.imageMean,'Laplacian posterior mean',lims,false);
    nexttile; imagesc(abs(L{k}.out.imageMean-S{k}.TrueImage)); axis image off; colorbar;
    colormap(gca,'parula'); title('|Laplacian mean - reference|');
end
saveplot(f,figDir,'laplacian_comparison');

f=canvas([1350 450]); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for k=1:2
    nexttile; semilogx(G{k}.stats.snapshotCounts,G{k}.stats.snapshotDistances(:,1),'-o', ...
        L{k}.stats.snapshotCounts,L{k}.stats.snapshotDistances(:,1),'-s','LineWidth',1.2);
    grid on; xlabel('Retained image samples averaged'); ylabel('\Delta_2'); title(labels{k});
    legend('Gradient','Laplacian','Location','best');
end
saveplot(f,figDir,'sample_averaging');
fprintf('Exported eleven report figures from verified MATLAB data.\n');
end

function f=canvas(sz)
f=figure('Color','w','Theme','light','Position',[20 20 sz]);
end
function imagePanel(x,tag,lims,bar)
if nargin<4, bar=true; end
imagesc(x); axis image off; colormap(gca,'gray');
if ~isempty(lims), clim(lims); end
if bar, colorbar; end
title(tag,'FontWeight','normal');
end
function spectrum(x,nu,tag)
imagesc(nu,nu,x); axis image; set(gca,'YDir','normal'); colorbar; colormap(gca,'parula');
xlabel('\nu_x (cycles/pixel)'); ylabel('\nu_y (cycles/pixel)'); title(tag,'FontWeight','normal');
end
function saveplot(f,folder,name)
exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','image','Resolution',220);
close(f);
end
