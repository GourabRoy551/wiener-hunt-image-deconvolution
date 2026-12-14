function audit = verifyLab1(rootDir,outDir)
%VERIFYLAB1 Recompute the existing Lab1 function without changing Lab1 files.
% Compare all stored distance curves and key metrics with a fresh MATLAB run.
if ~exist(outDir,'dir'), mkdir(outDir); end
stored=jsondecode(fileread(fullfile(rootDir,'Lab1','results','metrics.json')));
names={'DataOne','DataTwo'}; muGrid=logspace(-10,10,201);
rows={}; oracleRows={};
for k=1:2
    name=names{k}; S=load(fullfile(rootDir,'Enseigne','Deconv',[name '.mat']));
    y=S.Data; t=S.TrueImage; h=S.IR; n=size(y,1);
    H=MyFFT2RI(h,n); Y=MyFFT2(y); T=MyFFT2(t);
    R=regularizerPower(n,'gradient');
    nu=(-n/2:n/2-1)/n;
    [fx,fy]=meshgrid(nu,nu);
    analyticR=4*sin(pi*fx).^2+4*sin(pi*fy).^2;
    assert(max(abs(R-analyticR),[],'all')<1e-13);
    predicted=real(MyIFFT2(H.*T)); direct=zeros(n);
    for r=-3:3
        for c=-3:3
            direct=direct+h(r+4,c+4)*circshift(t,[r c]);
        end
    end
    convolutionDifference=norm(predicted-direct,'fro')/norm(direct,'fro');
    assert(convolutionDifference<1e-12);
    inverse=deconvWH(y,h,0); inverseD=pixelDistances(inverse,t);
    cleanInverse=deconvWH(predicted,h,0);
    cleanError=norm(cleanInverse-t,'fro')/norm(t,'fro');
    ds=zeros(numel(muGrid),3); maxFunctionDifference=0;
    for j=1:numel(muGrid)
        x=deconvWH(y,h,muGrid(j));
        independent=real(MyIFFT2(conj(H).*Y./(abs(H).^2+muGrid(j)*analyticR)));
        maxFunctionDifference=max(maxFunctionDifference, ...
            norm(x-independent,'fro')/max(norm(independent,'fro'),eps));
        ds(j,:)=pixelDistances(x,t);
    end
    reference=stored.(name);
    curveDifference=max(abs(ds-reference.distances),[],'all');
    assert(curveDifference<1e-8 && maxFunctionDifference<1e-10);
    [minima,idx]=min(ds,[],1); bestMu=muGrid(idx);
    assert(max(abs(minima-reference.minima(:)'))<1e-10);
    assert(max(abs(bestMu-reference.bestMu(:)'))<1e-12);
    noise=y-predicted; constant=mean(y,'all')*ones(n);
    result=struct('observedDistances',pixelDistances(y,t), ...
        'inverseDistances',inverseD,'inverseRange',[min(inverse,[],'all') max(inverse,[],'all')], ...
        'bestMu',bestMu,'minima',minima,'curveMaxAbsDifference',curveDifference, ...
        'existingFunctionMaxRelativeDifference',maxFunctionDifference, ...
        'spatialConvolutionRelativeDifference',convolutionDifference, ...
        'noiselessInverseRelativeError',cleanError,'noiseStd',std(noise(:)), ...
        'noiseRMS',sqrt(mean(noise.^2,'all')), ...
        'snrUsingTrueImageDB',10*log10(sum(t.^2,'all')/sum(noise.^2,'all')), ...
        'snrUsingBlurredImageDB',10*log10(sum(predicted.^2,'all')/sum(noise.^2,'all')), ...
        'dcRawFFT',abs(sum(y,'all')),'dcUnitaryFFT',abs(Y(n/2+1,n/2+1)), ...
        'limitDistances',pixelDistances(constant,t),'atMu01',pixelDistances(deconvWH(y,h,0.1),t), ...
        'displayMu',[1e-6 1e-4 1e-3 1e-2 0.1 1 100 1e4]);
    result.displayDistances=zeros(numel(result.displayMu),3);
    for j=1:numel(result.displayMu)
        result.displayDistances(j,:)=pixelDistances(deconvWH(y,h,result.displayMu(j)),t);
    end
    kinds={'gradient','laplacian','laplacian8','separable'};
    for q=1:numel(kinds)
        power=regularizerPower(n,kinds{q}); errors=zeros(size(muGrid));
        for j=1:numel(muGrid)
            x=real(MyIFFT2(conj(H).*Y./(abs(H).^2+muGrid(j)*power)));
            tmp=pixelDistances(x,t); errors(j)=tmp(1);
        end
        [v,j]=min(errors); result.penalties.(kinds{q})=struct('mu',muGrid(j),'delta2',v);
        oracleRows(end+1,:)={name,kinds{q},muGrid(j),v};
    end
    audit.(name)=result;
    for j=1:3
        rows(end+1,:)={name,j,bestMu(j),minima(j),reference.minima(j),curveDifference};
    end
    writematrix([muGrid(:) ds],fullfile(outDir,[name '_recomputed_curves.csv']));
    fprintf('Lab1 %s PASS: distance curve max difference %.3g; optimal mu %.8g, %.8g, %.8g\n', ...
        name,curveDifference,bestMu);
end
writetable(cell2table(rows,'VariableNames',{'Dataset','DistanceIndex','OptimalMu', ...
    'MinimumDistance','ExistingMinimum','WholeCurveMaxAbsDifference'}),fullfile(outDir,'lab1_comparison.csv'));
writetable(cell2table(oracleRows,'VariableNames',{'Dataset','Penalty','OptimalMu','MinimumDelta2'}), ...
    fullfile(outDir,'penalty_oracles.csv'));
save(fullfile(outDir,'lab1_verification.mat'),'audit');
fid=fopen(fullfile(outDir,'lab1_verification.json'),'w');
fprintf(fid,'%s',jsonencode(audit,PrettyPrint=true)); fclose(fid);
end
