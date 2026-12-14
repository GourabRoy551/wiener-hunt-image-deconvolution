function out = gibbsWH(y, psf, opts)
%GIBBSWH TP2 Table 1, using the supplied Fourier and sampling helpers.
% No ground truth is accepted. Defaults reproduce the report's 1000 steps,
% burn-in 100, zero Gamma hyperparameters and the PDF's N/2 shape.
% The N/2 convention follows the handout. With a strictly intrinsic prior,
% rank(D'*D)/2=(N-1)/2 can instead be selected with opts.intrinsicRank=true.
if nargin < 3, opts = struct(); end
defaults = struct('iterations',1000,'burnin',100,'seed',20261214, ...
    'regularizer','gradient','gammaSampler','provided', ...
    'initialImage',y,'intrinsicRank',false,'alphaE',0,'betaE',0, ...
    'alphaX',0,'betaX',0,'collectImages',true);
fields = fieldnames(defaults);
for j=1:numel(fields)
    if ~isfield(opts,fields{j}), opts.(fields{j})=defaults.(fields{j}); end
end
validateattributes(y,{'double'},{'real','finite','square'});
n = size(y,1); np = numel(y);
assert(mod(n,2)==0 && opts.burnin<opts.iterations && opts.burnin>=0);
assert(isequal(size(opts.initialImage),size(y)));
if ~any(opts.initialImage(:))
    error('gibbsWH:ZeroStart','Zero start is invalid with betaX=0: roughness is zero.');
end
rng(opts.seed,'twister');
H = MyFFT2RI(psf,n); h2 = abs(H).^2;
R = regularizerPower(n,opts.regularizer); Y = MyFFT2(y);
X = MyFFT2(opts.initialImage);
rankPrior = np;
if opts.intrinsicRank, rankPrior = sum(R(:)>1e-12); end
chain = zeros(opts.iterations,3);
meanX = zeros(n); m2 = zeros(n); conditionalMean = zeros(n); cm2=zeros(n);
meanConditionalVariance=0; lastConditionalMean=zeros(n);
snapCounts=unique([1 10 100 opts.iterations-opts.burnin]);
snapshots=cell(size(snapCounts)); retained=0;
clockStart=tic;
for k=1:opts.iterations
    % Steps (a),(b): Parseval preserves energies for the unitary image FFT.
    errorPower=sum(abs(Y-H.*X).^2,'all');
    roughness=sum(R.*abs(X).^2,'all');
    assert(errorPower>0 && roughness>0,'Invalid zero conditional rate.');
    ge=gammaDraw(opts.alphaE+np/2,opts.betaE+errorPower/2,opts.gammaSampler);
    gx=gammaDraw(opts.alphaX+rankPrior/2,opts.betaX+roughness/2,opts.gammaSampler);
    % Step (c): equations (9),(10). Cov is a VARIANCE, not its square root.
    Cov=1./(ge*h2+gx*R); Moy=ge*Cov.*conj(H).*Y;
    X=RNDGauss(Moy,Cov); % Preserves conjugate symmetry of a real image.
    chain(k,:)=[ge gx gx/ge];
    if k>opts.burnin && opts.collectImages
        retained=retained+1;
        spatial=real(MyIFFT2(X)); cm=real(MyIFFT2(Moy));
        % Welford avoids subtracting two almost equal large second moments.
        delta=spatial-meanX; meanX=meanX+delta/retained;
        m2=m2+delta.*(spatial-meanX);
        delta=cm-conditionalMean; conditionalMean=conditionalMean+delta/retained;
        cm2=cm2+delta.*(cm-conditionalMean);
        meanConditionalVariance=meanConditionalVariance+ ...
            (mean(Cov,'all')-meanConditionalVariance)/retained;
        lastConditionalMean=cm;
        slot=find(snapCounts==retained,1);
        if ~isempty(slot), snapshots{slot}=meanX; end
    end
    if mod(k,500)==0
        fprintf('  %s %s seed %d: %d/%d, mu %.6g\n', ...
            opts.regularizer,opts.gammaSampler,opts.seed,k,opts.iterations,gx/ge);
    end
end
post=chain(opts.burnin+1:end,:);
out=struct('options',rmfield(opts,'initialImage'),'chain',chain, ...
    'elapsedSeconds',toc(clockStart),'posteriorMeanParameters',mean(post,1), ...
    'posteriorStdParameters',std(post,0,1),'posteriorInterval95', ...
    prctile(post,[2.5 97.5],1),'snapshotCounts',snapCounts);
if opts.collectImages
    out.imageMean=meanX; out.imageStd=sqrt(m2/(retained-1));
    out.lastSample=real(MyIFFT2(X)); out.runningMeans=snapshots;
    out.conditionalMeanAverage=conditionalMean;
    out.conditionalVarianceMean=meanConditionalVariance;
    out.marginalStdRaoBlackwell=sqrt(meanConditionalVariance+cm2/(retained-1));
    out.lastConditionalMean=lastConditionalMean;
end
out.finalImaginaryRelative=norm(imag(MyIFFT2(X)),'fro')/ ...
    max(norm(real(MyIFFT2(X)),'fro'),eps);
assert(all(isfinite(chain),'all') && all(chain>0,'all'));
assert(out.finalImaginaryRelative<1e-12,'Conjugate symmetry was lost.');
end

function value=gammaDraw(shape,rate,method)
% RNDGamma approximates Gamma by Gaussian. At shape~32768 negatives have
% negligible probability; still detect invalid draws rather than clipping.
switch lower(method)
    case 'provided', value=RNDGamma(shape,rate);
    case 'exact', value=randg(shape)/rate; % Base MATLAB, Gamma shape/scale=1.
    otherwise, error('Unknown Gamma sampler: %s',method);
end
assert(isfinite(value) && value>0,'Invalid precision draw.');
end
