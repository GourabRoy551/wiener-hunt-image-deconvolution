function renderLab2Figures()
%RENDERLAB2FIGURES Regenerate the light-theme figures from saved MATLAB data.
codeDir=fileparts(mfilename('fullpath')); labDir=fileparts(codeDir);
rootDir=fileparts(labDir);
addpath(codeDir,fullfile(rootDir,'Enseigne','Deconv'));
set(groot,'defaultFigureVisible','off');
L=load(fullfile(labDir,'verification','lab1','lab1_verification.mat'),'audit');
names={'DataOne','DataTwo'}; kinds={'gradient','laplacian'};
for k=1:2
    name=names{k}; S=load(fullfile(rootDir,'Enseigne','Deconv',[name '.mat']));
    for q=1:2
        kind=kinds{q}; P=load(fullfile(labDir,'results',[name '_' kind '_gibbs.mat']),'out','stats');
        exportRunFigures(P.out,P.stats,S,L.audit.(name),kind,name,fullfile(labDir,'figures'));
    end
end
fprintf('Regenerated all twelve figures with a light theme.\n');
end
