function analyzeVerification()
%ANALYZEVERIFICATION Quantify convergence and the report's numerical claims.
% Run after lab2_main. This reads saved draws; it does not rerun experiments.
codeDir=fileparts(mfilename('fullpath')); labDir=fileparts(codeDir);
rootDir=fileparts(labDir); resDir=fullfile(labDir,'results');
addpath(codeDir,fullfile(rootDir,'Enseigne','Deconv'));
names={'DataOne','DataTwo'}; rows={}; diagnostics=struct();
for k=1:2
    name=names{k}; load(fullfile(resDir,[name '_gradient_gibbs.mat']),'out','stats');
    primary=out; primaryStats=stats;
    comparison=load(fullfile(resDir,[name '_sensitivity_different_seed.mat']));
    secondary=comparison.out;
    post=primary.chain(101:end,:); post2=secondary.chain(101:end,:);
    m=size(post,1); q=floor(m/2);
    split=cat(3,post(1:q,:),post(q+1:2*q,:),post2(1:q,:),post2(q+1:2*q,:));
    within=mean(var(split,0,1),3); between=q*var(mean(split,1),0,3);
    rhat=sqrt(((q-1)/q*within+between/q)./within);
    ess=zeros(1,3);
    for j=1:3, ess(j)=effectiveSize(post(:,j)); end
    d=struct('splitRhat',rhat,'effectiveSamplesApprox',ess, ...
        'monteCarloSEParameters',std(post,0,1)./sqrt(ess), ...
        'first50Mean',mean(primary.chain(1:50,:),1), ...
        'steps51to100Mean',mean(primary.chain(51:100,:),1), ...
        'retainedMean',mean(post,1),'last450Mean',mean(post(end-449:end,:),1));
    d.parameterAt50=primary.chain(50,:); d.parameterAt100=primary.chain(100,:);
    d.posteriorStdEmpirical=primaryStats.posteriorStdMean;
    d.posteriorStdRaoBlackwellRange=primaryStats.raoBlackwellStdRange;
    d.coverageEmpirical=primaryStats.coverage2StdPercent;
    d.pluginImageDifferencePercent=primaryStats.pluginRelativeImageDifferencePercent;
    d.pluginMeanMixtureDifferencePercent=primaryStats.raoBlackwellRelativePluginDifferencePercent;
    d.posteriorMeanVersusOracleRelativeErrorPercent= ...
        100*(primaryStats.distances(1)/primaryStats.oracle.delta2-1);
    % Difference between fixed-precision conditional covariance and the
    % hierarchical marginal covariance (law of total covariance).
    d.conditionalStd=sqrt(primary.conditionalVarianceMean);
    d.marginalStdMean=mean(primary.marginalStdRaoBlackwell,'all');
    diagnostics.(name)=d;
    for j=1:3
        rows(end+1,:)={name,j,rhat(j),ess(j),d.monteCarloSEParameters(j)};
    end
end
writetable(cell2table(rows,'VariableNames',{'Dataset','ParameterIndex','SplitRhat', ...
    'ApproximateESS','MonteCarloSE'}),fullfile(resDir,'convergence_diagnostics.csv'));
fid=fopen(fullfile(resDir,'additional_diagnostics.json'),'w');
fprintf(fid,'%s',jsonencode(diagnostics,PrettyPrint=true)); fclose(fid);
fprintf('%s\n',jsonencode(diagnostics,PrettyPrint=true));
end

function neff=effectiveSize(x)
% Initial positive paired autocorrelation estimate; diagnostic, not proof.
x=x-mean(x); n=numel(x); f=fft(x,2^nextpow2(2*n));
ac=real(ifft(f.*conj(f))); ac=ac(1:n)./(n-(0:n-1))'; ac=ac/ac(1);
total=0;
for j=2:2:min(n-1,400)
    pair=ac(j)+ac(j+1);
    if pair<=0, break; end
    total=total+pair;
end
neff=min(n,n/(1+2*total));
end
