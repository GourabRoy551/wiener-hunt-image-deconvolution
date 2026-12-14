function R = regularizerPower(n, kind)
%REGULARIZERPOWER Eigenvalues of D'*D for the periodic TP penalties.
% n is the image side length. The supplied MyFFT2RI fixes kernel centring.
switch lower(kind)
    case 'gradient'
        dc = MyFFT2RI([0 0 0; 0 -1 1; 0 0 0], n);
        dr = MyFFT2RI([0 0 0; 0 -1 0; 0 1 0], n);
        R = abs(dc).^2 + abs(dr).^2;
    case 'laplacian'
        d = MyFFT2RI([0 -1 0; -1 4 -1; 0 -1 0], n);
        R = abs(d).^2;
    case 'laplacian8'
        d = MyFFT2RI([-1 -1 -1; -1 8 -1; -1 -1 -1], n);
        R = abs(d).^2;
    case 'separable'
        d = MyFFT2RI([1 -2 1; -2 4 -2; 1 -2 1], n);
        R = abs(d).^2;
    otherwise
        error('Unknown penalty: %s', kind);
end
end
