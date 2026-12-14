function exportRunFigures(out,s,S,lab1,kind,name,figDir)
f=figure('Color','w','Theme','light','Position',[30 30 1450 420]); tiledlayout(1,3);
labels={'Noise precision gamma_e','Image precision gamma_x','mu = gamma_x/gamma_e'};
for j=1:3
    nexttile; semilogx(1:size(out.chain,1),out.chain(:,j),'LineWidth',0.8); hold on;
    xline(out.options.burnin,'--k','Burn-in');
    yline(out.posteriorMeanParameters(j),'--r','Retained mean'); grid on;
    xlabel('Iteration'); ylabel(labels{j}); title([name ' ' kind]);
end
exportgraphics(f,fullfile(figDir,[name '_' kind '_chains.png']),'Resolution',150); close(f);
f=figure('Color','w','Theme','light','Position',[30 30 1650 450]); tiledlayout(1,5);
ims={S.Data,out.imageMean,out.lastSample,S.TrueImage,out.imageStd};
titles={'Observed','Posterior mean','One posterior sample','Ground truth (evaluation only)','Posterior standard deviation'};
limits=[min(S.TrueImage,[],'all') max(S.TrueImage,[],'all')];
for j=1:5
    nexttile; imagesc(ims{j}); axis image off; colorbar;
    if j<5, clim(limits); colormap(gca,'gray'); else, colormap(gca,'parula'); end
    title(titles{j});
end
sgtitle(sprintf('%s, %s: mu %.5g, Delta2 %.5g',name,kind,s.mu,s.distances(1)));
exportgraphics(f,fullfile(figDir,[name '_' kind '_images.png']),'Resolution',150); close(f);
f=figure('Color','w','Theme','light','Position',[30 30 1100 430]); tiledlayout(1,2);
n=size(S.Data,1); H=MyFFT2RI(S.IR,n); R=regularizerPower(n,kind); Y=MyFFT2(S.Data);
mus=logspace(-4,0,180); ds=zeros(size(mus));
for j=1:numel(mus)
    x=real(MyIFFT2(conj(H).*Y./(abs(H).^2+mus(j)*R)));
    d=pixelDistances(x,S.TrueImage); ds(j)=d(1);
end
nexttile; loglog(mus,ds,'k','LineWidth',1.2); hold on; grid on;
xline(s.mu,'r-','Gibbs'); xline(lab1.penalties.(kind).mu,'b--','Grid oracle');
xlabel('mu'); ylabel('Relative squared error Delta2'); title([name ': oracle comparison']);
nexttile; semilogx(s.snapshotCounts,s.snapshotDistances(:,1),'-o'); grid on;
xlabel('Retained samples averaged'); ylabel('Delta2 of running mean'); title('Monte Carlo averaging');
exportgraphics(f,fullfile(figDir,[name '_' kind '_comparison.png']),'Resolution',150); close(f);
end
