function [RMMs,EOFs,Ds,info]=rmm(olr,u200,u850,enso_index,lat,time,base)
% Calculate two locally fitted RMM components. Input order is OLR,U200,U850.
% Fields are lon x lat x day on the same regular global longitude grid.
% time (optional) is consecutive daily datetime or MATLAB serial date.
% base (optional) is a logical mask of training days. Use a leading period
% to project later dates with frozen preprocessing, scaling and EOFs.
% The raw EOF axes need orientation before assigning WH04 phase numbers.
validateattributes(olr,{'numeric'},{'real','nonempty','3d'});
validateattributes(u200,{'numeric'},{'real','size',size(olr)});
validateattributes(u850,{'numeric'},{'real','size',size(olr)});
[nx,ny,nt]=size(olr);
validateattributes(lat,{'numeric'},{'vector','finite','real','numel',ny,'>=',-90,'<=',90});
lat=double(lat(:));
band=find(abs(lat)<=15);
if isempty(band) || numel(unique(lat))~=ny
    error('mMJO:latitude','Supply distinct latitudes with data between 15 S and 15 N.')
end
if nt<=120
    error('mMJO:time','The filter needs 120 preceding daily values.')
end
month_pos=[];
if nargin>=6 && ~isempty(time)
    if isdatetime(time)
        time=datenum(time);
    end
    validateattributes(time,{'numeric'},{'real','vector','finite','numel',nt});
    time=double(time(:));
    if any(diff(time)~=1)
        error('mMJO:time','Supply consecutive daily dates. Insert NaN for missing days.')
    end
    [y,m,d]=datevec(time);
    month_pos=m+(d-0.5)./eomday(y,m)-0.5;
end
if nargin<7 || isempty(base)
    base=true(nt,1);
end
validateattributes(base,{'logical'},{'vector','numel',nt});
base=base(:);
if ~isempty(enso_index)
    validateattributes(enso_index,{'numeric'},{'real','vector','numel',nt});
end
%% Extract Intraseasonal Features
fields={olr,u850,u200};
olr_full=nan(3*nx,nt);
for k=1:3
    for i=1:nx
        total=zeros(nt,1);
        weights=zeros(nt,1);
        for j=band'
            olr_here=double(reshape(fields{k}(i,j,:),[],1));
            olr_here(~isfinite(olr_here))=nan;
            % remove harmonic
            olr_here=olr_here-harmonic(olr_here,base);
            % remove enso
            if ~isempty(enso_index)
                olr_here=rmenso(olr_here,enso_index,month_pos,base);
            end
            % remove the mean of the previous 120 complete days
            pre=movmean(olr_here,[119 0],'includenan');
            olr_here=olr_here-[nan;pre(1:end-1)];
            olr_here(1:120)=nan;
            % average over available latitudes using the same weights below
            ok=isfinite(olr_here);
            total(ok)=total(ok)+cosd(lat(j))*olr_here(ok);
            weights(ok)=weights(ok)+cosd(lat(j));
        end
        ok=weights>0;
        olr_full((k-1)*nx+i,ok)=total(ok)./weights(ok);
    end
end
%% Field normalization
valid=all(isfinite(olr_full),1);
fit=base' & valid;
if nnz(fit)<3
    error('mMJO:base','Need at least three complete training days after filtering.')
end
field_scale=nan(3,1);
for k=1:3
    rows=(k-1)*nx+(1:nx);
    field_scale(k)=sqrt(mean(var(olr_full(rows,fit),0,2)));
    if ~(isfinite(field_scale(k)) && field_scale(k)>0)
        error('mMJO:scale','A training field has zero or invalid variance.')
    end
    olr_full(rows,:)=olr_full(rows,:)./field_scale(k);
end
%% EOF and projection
[EOFs,~,Ds,projection]=eof(olr_full(:,fit));
if length(Ds)<2
    error('mMJO:rank','Need at least two independent EOF modes.')
end
EOFs=EOFs(:,1:2);
Ds=Ds(1:2);
centre=mean(olr_full(:,fit),2);
RMMs=nan(2,nt);
RMMs(:,valid)=projection(:,1:2)'*(olr_full(:,valid)-centre);
info=struct('field_scale',field_scale,'centre',centre,'projection',projection(:,1:2),...
    'fit',fit,'valid',valid);
end
