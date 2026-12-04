function s = sort_eig(v)
%SORT_EIG Sort a complex spectrum by real then imaginary part, for comparison.
v = v(:);
[~, i] = sortrows([real(v), imag(v)], [1 2]);
s = v(i);
end
