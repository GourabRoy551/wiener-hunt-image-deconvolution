function lab2_main()
%LAB2_MAIN Complete TP2 in MATLAB and verify the unchanged combined report.
% Run from the course IR directory:
% matlab -batch "addpath('Lab_Work/Lab2/code'); lab2_main"
% Provided data/helpers, existing Lab1 files and original DOCX are read-only.
codeDir=fileparts(mfilename('fullpath')); labDir=fileparts(codeDir);
rootDir=fileparts(labDir); outDir=fullfile(labDir,'results');
figDir=fullfile(labDir,'figures'); verifyDir=fullfile(labDir,'verification');
addpath(codeDir,fullfile(rootDir,'Enseigne','Deconv'),fullfile(rootDir,'Lab1','code'));
set(groot,'defaultFigureVisible','off','defaultAxesFontSize',11);
diary(fullfile(outDir,'matlab_run.log')); cleanup=onCleanup(@()diary('off'));
fprintf('MATLAB %s; verification run started %s\n',version,datestr(now,31));
checks=verifyHelpers();
save(fullfile(verifyDir,'helper_checks.mat'),'checks');
lab1=verifyLab1(rootDir,fullfile(verifyDir,'lab1'));
names={'DataOne','DataTwo'}; kinds={'gradient','laplacian'};
summaryRows={}; stressRows={}; allStats=struct();
for k=1:numel(names)
    name=names{k}; S=load(fullfile(rootDir,'Enseigne','Deconv',[name '.mat']));
    for q=1:numel(kinds)
        kind=kinds{q}; fprintf('\nPrimary run: %s %s\n',name,kind);
        opts=struct('seed',20261214+k,'regularizer',kind);
        out=gibbsWH(S.Data,S.IR,opts);
        stats=evaluateRun(out,S,lab1.(name),kind);
        allStats.(name).(kind)=stats;
        save(fullfile(outDir,[name '_' kind '_gibbs.mat']),'out','stats','-v7.3');
        summaryRows(end+1,:)=summaryRow(name,kind,stats);
        exportRunFigures(out,stats,S,lab1.(name),kind,name,figDir);
        writetable(array2table(out.chain,'VariableNames',{'GammaE','GammaX','Mu'}), ...
            fullfile(outDir,[name '_' kind '_chain.csv']));
        fprintf('RESULT %s %s: gamma_e %.7g, gamma_x %.7g, mu %.7g, sigma %.7g, Delta2 %.7g\n', ...
            name,kind,stats.gammaE,stats.gammaX,stats.mu,stats.sigmaE,stats.distances(1));
    end
    % Report claims: changed seed/start, exact Gamma, short burn-in. Verify
    % them explicitly; truth is used only in this labelled sensitivity run.
    reference=allStats.(name).gradient.mu;
    variants={'different_seed','truth_start','noise_start','exact_gamma','long_chain','intrinsic_rank'};
    for j=1:numel(variants)
        label=variants{j};
        opts=struct('seed',20261300+k,'regularizer','gradient','collectImages',false);
        switch label
            case 'truth_start', opts.initialImage=S.TrueImage;
            case 'noise_start'
                rng(987+k,'twister'); opts.initialImage=10*randn(size(S.Data));
            case 'exact_gamma', opts.gammaSampler='exact';
            case 'long_chain', opts.iterations=3000; opts.burnin=1000;
            case 'intrinsic_rank', opts.intrinsicRank=true;
        end
        fprintf('\nSensitivity: %s %s\n',name,label);
        out=gibbsWH(S.Data,S.IR,opts);
        mu=out.posteriorMeanParameters(3);
        stressRows(end+1,:)={name,label,out.options.iterations,out.options.burnin, ...
            out.posteriorMeanParameters(1),out.posteriorMeanParameters(2),mu,100*(mu/reference-1)};
        save(fullfile(outDir,[name '_sensitivity_' label '.mat']),'out');
    end
end
summary=cell2table(summaryRows,'VariableNames',{'Dataset','Penalty','GammaE','GammaEStd', ...
    'GammaX','GammaXStd','Mu','MuLower95','MuUpper95','NoiseStd','Delta2','Delta1','DeltaInf', ...
    'PosteriorStdMean','Coverage2StdPercent','OracleMu','OracleDelta2','PluginImageDifferencePercent','ElapsedSeconds'});
writetable(summary,fullfile(outDir,'lab2_summary.csv'));
sensitivity=cell2table(stressRows,'VariableNames',{'Dataset','Variant','Iterations','Burnin', ...
    'GammaE','GammaX','Mu','MuDifferenceFromPrimaryPercent'});
writetable(sensitivity,fullfile(outDir,'sensitivity.csv'));
save(fullfile(outDir,'verification_results.mat'),'allStats','lab1','checks','summary','sensitivity');
fid=fopen(fullfile(outDir,'lab2_statistics.json'),'w');
fprintf(fid,'%s',jsonencode(allStats,PrettyPrint=true)); fclose(fid);
disp(summary); disp(sensitivity);
fprintf('Completed %s\n',datestr(now,31));
end

function s=evaluateRun(out,S,lab1,kind)
post=out.chain(out.options.burnin+1:end,:); n=size(S.Data,1);
means=mean(post,1); sd=std(post,0,1); ci=out.posteriorInterval95;
H=MyFFT2RI(S.IR,n); R=regularizerPower(n,kind); Y=MyFFT2(S.Data);
plugin=real(MyIFFT2(conj(H).*Y./(abs(H).^2+means(3)*R)));
err=out.imageMean-S.TrueImage;
s=struct('gammaE',means(1),'gammaX',means(2),'mu',means(3), ...
    'gammaEStd',sd(1),'gammaXStd',sd(2),'muStd',sd(3), ...
    'muCI95',ci(:,3)','sigmaE',means(1)^(-0.5),'distances',pixelDistances(out.imageMean,S.TrueImage), ...
    'lastSampleDistances',pixelDistances(out.lastSample,S.TrueImage), ...
    'posteriorStdMean',mean(out.imageStd,'all'),'posteriorStdRange',[min(out.imageStd,[],'all') max(out.imageStd,[],'all')], ...
    'coverage2StdPercent',100*mean(abs(err)<=2*out.imageStd,'all'), ...
    'raoBlackwellStdMean',mean(out.marginalStdRaoBlackwell,'all'), ...
    'raoBlackwellStdRange',[min(out.marginalStdRaoBlackwell,[],'all') max(out.marginalStdRaoBlackwell,[],'all')], ...
    'raoBlackwellCoveragePercent',100*mean(abs(err)<=2*out.marginalStdRaoBlackwell,'all'), ...
    'conditionalStd',sqrt(out.conditionalVarianceMean), ...
    'pluginRelativeImageDifferencePercent',100*norm(out.imageMean-plugin,'fro')/norm(plugin,'fro'), ...
    'pluginDelta2',pixelDistances(plugin,S.TrueImage), ...
    'raoBlackwellRelativePluginDifferencePercent',100*norm(out.conditionalMeanAverage-plugin,'fro')/norm(plugin,'fro'), ...
    'elapsedSeconds',out.elapsedSeconds,'oracle',lab1.penalties.(kind), ...
    'firstMu',out.chain(1,3),'firstGammaE',out.chain(1,1),'firstGammaX',out.chain(1,2), ...
    'imaginaryRelative',out.finalImaginaryRelative);
s.snapshotCounts=out.snapshotCounts;
s.snapshotDistances=zeros(numel(out.snapshotCounts),3);
for j=1:numel(out.snapshotCounts)
    s.snapshotDistances(j,:)=pixelDistances(out.runningMeans{j},S.TrueImage);
end
s.firstHalfMean=mean(post(1:floor(end/2),:),1);
s.secondHalfMean=mean(post(floor(end/2)+1:end,:),1);
s.gammaEAveragedSigma=mean(post(:,1).^(-0.5));
s.muRatioOfMeans=means(2)/means(1);
end

function r=summaryRow(name,kind,s)
r={name,kind,s.gammaE,s.gammaEStd,s.gammaX,s.gammaXStd,s.mu,s.muCI95(1),s.muCI95(2), ...
    s.sigmaE,s.distances(1),s.distances(2),s.distances(3),s.posteriorStdMean, ...
    s.coverage2StdPercent,s.oracle.mu,s.oracle.delta2,s.pluginRelativeImageDifferencePercent,s.elapsedSeconds};
end

