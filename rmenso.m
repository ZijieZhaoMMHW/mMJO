function Yd=rmenso(Y,enso,month_pos,base)
% Remove the component linearly related to a daily ENSO predictor.
% Optional month_pos is continuous month number (month centre = 1,...,12).
% With month_pos, fit each calendar month and interpolate cyclically.
validateattributes(Y,{'numeric'},{'vector','real','nonempty'});
validateattributes(enso,{'numeric'},{'vector','real','numel',numel(Y)});
Y=double(Y(:));
enso=double(enso(:));
if nargin<4 || isempty(base)
    base=true(size(Y));
end
validateattributes(base,{'logical'},{'vector','numel',numel(Y)});
ok=isfinite(Y) & isfinite(enso);
if nargin<3 || isempty(month_pos)
    month_pos=ones(size(Y));
    nm=1;
else
    validateattributes(month_pos,{'numeric'},{'vector','finite','numel',numel(Y),'>=',0.5,'<',12.5});
    month_pos=month_pos(:);
    nm=12;
end
coeffs=nan(nm,2);
for i=1:nm
    use=ok & base(:) & round(month_pos)==i;
    if nnz(use)<2
        continue
    end
    X=[ones(nnz(use),1) enso(use)];
    if rank(X)==2
        coeffs(i,:)=(X\Y(use))';
    else
        % A constant predictor contains no identifiable ENSO slope.
        coeffs(i,:)=[mean(Y(use)) 0];
    end
end
if nm==12
    coeffs=interp1((0:13)',coeffs([12 1:12 1],:),month_pos,'linear');
end
Yd=Y-coeffs(:,1)-enso.*coeffs(:,2);
Yd(~ok)=nan;
end
