function Yfit=harmonic(Y,base)
% Fit the mean and first three annual harmonics to a continuous daily series.
% base is an optional logical mask selecting the days used in the fit.
validateattributes(Y,{'numeric'},{'vector','nonempty','real'});
Y=double(Y(:));
if nargin<2 || isempty(base)
    base=true(size(Y));
end
validateattributes(base,{'logical'},{'vector','numel',numel(Y)});
t=(1:length(Y))';
X=ones(length(Y),7);
for i=1:3
    X(:,2*i)=cos(2*pi*i*t/365.25);
    X(:,2*i+1)=sin(2*pi*i*t/365.25);
end
ok=base(:) & isfinite(Y);
Yfit=nan(size(Y));
if nnz(ok)>=7 && rank(X(ok,:))==7
    offset=Y(find(ok,1));
    coeffs=X(ok,:)\(Y(ok)-offset);
    Yfit=offset+X*coeffs;
end
end
