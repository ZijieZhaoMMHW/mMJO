function [RMMs,Q]=rmm_align(PCs,reference,base)
% Orient two local PCs to two reference RMM axes on calibration days only.
% Q is orthogonal, including possible reflection. It preserves amplitude.
% Apply Q*PCs to later data and EOFs*Q' to the corresponding loadings.
validateattributes(PCs,{'numeric'},{'real','2d','nrows',2});
validateattributes(reference,{'numeric'},{'real','size',size(PCs)});
validateattributes(base,{'logical'},{'vector','numel',size(PCs,2)});
ok=base(:)' & all(isfinite(PCs),1) & all(isfinite(reference),1);
A=double(reference(:,ok))*double(PCs(:,ok))';
if nnz(ok)<3 || rank(A)<2
    error('mMJO:align','Need paired, non-collinear calibration data.')
end
[U,~,V]=svd(A);
Q=U*V';
RMMs=Q*double(PCs);
end
