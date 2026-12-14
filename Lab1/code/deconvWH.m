function [xhat, G] = deconvWH(y, h, mu, regType)
%DECONVWH Periodic Wiener-Hunt image restoration using Fourier multipliers.
% y: even square real image; h: odd square centred PSF; mu: nonnegative.
% regType: 'gradient' (default) or 'laplacian'. No system matrices are built.
if nargin < 4, regType = 'gradient'; end
validateattributes(y, {'double'}, {'real','finite','2d','square'});
validateattributes(mu, {'numeric'}, {'real','finite','scalar','nonnegative'});
N = size(y,1);
assert(mod(N,2)==0, 'Provided FFT helpers require an even image size.');
validateattributes(h, {'double'}, {'real','finite','2d','square'});
assert(mod(size(h,1),2)==1 && size(h,1)<=N, 'PSF must be odd and fit image.');
H = MyFFT2RI(h,N); % PSF eigenvalues, without image-FFT normalisation.
switch lower(regType)
    case 'gradient'
        Dc = MyFFT2RI([0 0 0;0 -1 1;0 0 0],N);
        Dr = MyFFT2RI([0 0 0;0 -1 0;0 1 0],N);
        absD2 = abs(Dc).^2 + abs(Dr).^2;
    case 'laplacian'
        D = MyFFT2RI([0 -1 0;-1 4 -1;0 -1 0],N);
        absD2 = abs(D).^2;
    otherwise
        error('Unknown regulariser: %s',regType);
end
denominator = abs(H).^2 + mu*absD2;
G = zeros(N);
if mu == 0
    % Only numerically zero frequencies are suppressed, not small nonzeros.
    % This is a documented pseudoinverse, not a hidden stabilising parameter.
    cutoff = eps(max(abs(H(:))));
    valid = abs(H)>cutoff;
    if any(~valid(:))
        warning('deconvWH:SingularInverse', ...
            '%d numerical-zero bins set to zero (cutoff %.3g).',sum(~valid(:)),cutoff);
    end
else
    valid = denominator>0;
    if any(~valid(:)), warning('deconvWH:Nullspace','Unidentified bins set to zero.'); end
end
G(valid) = conj(H(valid))./denominator(valid);
xhat = real(MyIFFT2(G.*MyFFT2(y))); % Discard roundoff-level imaginary part.
end
