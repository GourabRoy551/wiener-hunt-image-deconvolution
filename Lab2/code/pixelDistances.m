function d = pixelDistances(x, truth)
%PIXELDISTANCES The three pixel-vector distances in TP1, page 6.
% Delta2 is a relative SQUARED error; matrix induced norms are not used.
e = x(:) - truth(:); t = truth(:);
d = [sum(e.^2)/sum(t.^2), sum(abs(e))/sum(abs(t)), ...
     max(abs(e))/max(abs(t))];
end
