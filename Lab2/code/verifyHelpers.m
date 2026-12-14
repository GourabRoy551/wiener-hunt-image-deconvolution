function checks=verifyHelpers()
%VERIFYHELPERS Verify the supplied transforms and stochastic sample scaling.
rng(73,'twister'); n=16; np=n*n; x=randn(n); X=MyFFT2(x);
checks.parsevalRelativeError=abs(sum(x.^2,'all')-sum(abs(X).^2,'all'))/sum(x.^2,'all');
checks.fftRoundTrip=norm(MyIFFT2(X)-x,'fro')/norm(x,'fro');
assert(checks.parsevalRelativeError<1e-12 && checks.fftRoundTrip<1e-12);
R=regularizerPower(n,'gradient'); H=MyFFT2RI(ones(3)/9,n);
cov=1./(20*abs(H).^2+0.2*R); expected=mean(cov,'all');
energy=0; meanImage=zeros(n); draws=2000;
for j=1:draws
    F=RNDGauss(zeros(n),cov); spatial=MyIFFT2(F);
    assert(norm(imag(spatial),'fro')<1e-11);
    spatial=real(spatial); energy=energy+mean(spatial.^2,'all');
    meanImage=meanImage+spatial/draws;
end
checks.gaussianEnergyRatio=(energy/draws)/expected;
checks.gaussianMeanRMS=sqrt(mean(meanImage.^2,'all'));
assert(abs(checks.gaussianEnergyRatio-1)<0.02,'Incorrect Gaussian variance scaling.');
shape=32768; rate=1500; gd=zeros(50000,1);
for j=1:numel(gd), gd(j)=RNDGamma(shape,rate); end
checks.gammaMeanRelativeError=abs(mean(gd)-shape/rate)/(shape/rate);
checks.gammaVarianceRelativeError=abs(var(gd)-shape/rate^2)/(shape/rate^2);
assert(checks.gammaMeanRelativeError<0.001 && checks.gammaVarianceRelativeError<0.03);
checks.gradientZeroModes=sum(R(:)<1e-12);
assert(checks.gradientZeroModes==1);
fprintf('PASS: FFT scaling, Gaussian reality/variance, Gamma moments, DC nullspace.\n');
end
