function [EOFs,PCs,Ds,projection]=eof(data)
% Covariance EOFs for space x time. Return only nonzero modes.
% PCs have unit sample variance. EOFs*PCs reconstructs centred data.
% Incomplete columns have NaN PCs and do not enter the fit.
validateattributes(data,{'numeric'},{'2d','real','nonempty'});
ok=all(isfinite(data),1);
if nnz(ok)<2
    error('mMJO:eof','EOF analysis needs at least two complete days.')
end
F=double(data(:,ok));
F=F-F(:,1); % keep constant rows exactly zero
F=F-mean(F,2);
% calculating EOFs and their explained variance
[U,S,~]=svd(F,'econ');
if min(size(S))==1
    s=S(1,1);
else
    s=diag(S);
end
keep=s>max(size(F))*eps(max(s));
if ~any(keep)
    error('mMJO:eof','No nonzero variance in the input.')
end
s=s(keep);
U=U(:,1:nnz(keep));
Ds=(s./norm(s)).^2;
% normalization
scale=s./sqrt(nnz(ok)-1);
EOFs=U.*scale';
projection=U./scale';
PCs=nan(length(s),size(data,2));
PCs(:,ok)=projection'*F;
end
