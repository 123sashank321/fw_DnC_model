function F = real_modal(p)
%REAL_MODAL Real block-diagonal matrix with the conjugate-closed spectrum p.
%   Real poles give 1x1 blocks, complex pairs give [s w; -w s].
p = p(:);
used = false(size(p));
blocks = {};
for k = 1:numel(p)
    if used(k), continue; end
    used(k) = true;
    if abs(imag(p(k))) < 1e-12
        blocks{end+1} = real(p(k));                     %#ok<AGROW>
    else
        s = real(p(k));  w = abs(imag(p(k)));
        blocks{end+1} = [s, w; -w, s];                  %#ok<AGROW>
        j = find(~used & abs(p - conj(p(k))) < 1e-9, 1);
        used(j) = true;
    end
end
F = blkdiag(blocks{:});
end
