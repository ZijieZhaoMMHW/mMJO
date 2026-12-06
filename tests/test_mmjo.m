function test_mmjo
% Regression tests. Run test_mmjo from MATLAB after adding this folder.
addpath(fileparts(fileparts(mfilename('fullpath'))));
rng(314);
%% Harmonics and ENSO regression
t=(1:1096)';
y=3+cos(2*pi*t/365.25)-2*sin(6*pi*t/365.25);
z=y; z(113)=nan;
assert(max(abs(harmonic(z)-y))<1e-10);
base=t<730; z(~base)=z(~base)+100;
assert(max(abs(harmonic(z,base)-y))<1e-10);
e=sin(t/96); z=2+4*e; z(19)=nan; e(37)=nan;
p=rmenso(z,e);
assert(all(isnan(p([19 37]))) && max(abs(p(isfinite(p))))<1e-10);
assert(max(abs(rmenso(1:7,ones(1,7))-(-3:3)'))<1e-12);
m=repmat((1:12)',6,1); e=randn(size(m));
z=m+sin(m).*e; p=rmenso(z,e,m,true(size(m)));
assert(max(abs(p))<1e-10);
%% EOF shape, normalization, rank deficiency and incomplete days
x=randn(2,25); x=[x;x(1,:)+x(2,:)]; x(2,4)=nan;
[L,P,D,W]=eof(x); ok=all(isfinite(x),1);
f=x(:,ok)-mean(x(:,ok),2);
assert(isequal(size(L),[3 2]) && all(isnan(P(:,4))));
assert(norm(L*P(:,ok)-f,'fro')<1e-11 && norm(P(:,ok)-W'*f,'fro')<1e-11);
assert(max(abs(std(P(:,ok),0,2)-1))<1e-12 && abs(sum(D)-1)<1e-12);
[L1,P1,D1]=eof(1:9);
assert(isscalar(D1) && D1==1 && norm(L1*P1-(-4:4))<1e-11);
must_fail(@()eof(repmat([0.1;0.7],1,19)),'mMJO:eof');
assert(all(harmonic(0.1*ones(1,100))==0.1));
%% Compare complete RMM preprocessing with an explicit scalar reference
n=600; nx=3; lat=[-30 -15 0 15 30]; time=datenum(2008,1,1)+(0:n-1);
base=(1:n)<=470;
a=randn(nx,5,n); b=randn(nx,5,n); c=randn(nx,5,n);
a(1,2,200)=nan; a(2,2:4,300)=nan;
[R,L,D,info]=rmm(a,b,c,[],lat,time,base);
% Recompute every background with t-120:t-1; renormalize over finite cells.
f=nan(3*nx,n); fields={a,c,b};
for k=1:3
    for i=1:nx
        h=nan(3,n);
        for j=1:3
            raw=reshape(fields{k}(i,j+1,:),[],1);
            v=raw-harmonic(raw,base);
            for tt=121:n
                h(j,tt)=v(tt)-mean(v(tt-120:tt-1));
            end
        end
        w=cosd(lat(2:4))'.*isfinite(h); h(~isfinite(h))=0;
        f((k-1)*nx+i,:)=sum(h.*w,1)./sum(w,1);
    end
end
ok=all(isfinite(f),1); fit=base & ok;
assert(isequal(info.valid,ok) && isequal(info.fit,fit));
assert(~any(ok(1:120)) && ok(121) && all(~ok(300:420)) && ok(421));
for k=1:3
    rows=(1:nx)+(k-1)*nx;
    s=sqrt(mean(var(f(rows,fit),0,2)));
    assert(abs(info.field_scale(k)-s)<1e-10);
    f(rows,:)=f(rows,:)/s;
end
assert(norm(info.centre-mean(f(:,fit),2))<1e-10);
ref=info.projection'*(f(:,ok)-info.centre);
assert(max(abs(ref(:)-reshape(R(:,ok),[],1)))<1e-9);
% Check that the subspace is the leading covariance pair.
C=cov(f(:,fit)'); [~,S,~]=svd(C); ev=diag(S);
assert(max(abs(D-ev(1:2)/sum(ev)))<1e-12);
assert(norm(C*L-L*diag(ev(1:2)),'fro')<1e-10);
% A future perturbation and a change outside the tropical band must not alter training.
a(:,[1 5],:)=1000; a(:,:,501:end)=a(:,:,501:end)+123;
[R1,L1,D1]=rmm(a,b,c,[],lat',time,base);
assert(norm(L-L1,'fro')<1e-9 && norm(D-D1)<1e-12);
ii=ok & (1:n)<=500;
assert(norm(R(:,ii)-R1(:,ii),'fro')<1e-8);
% Five-argument interface and both forms of latitude.
[R1,~,~]=rmm(a,b,c,[],lat);
[R2,~,~]=rmm(a,b,c,[],lat');
assert(isequaln(R1,R2));
must_fail(@()rmm(0.1*ones(size(a)),b,c,[],lat),'mMJO:scale');
bad=time; bad(99)=bad(99)+1;
must_fail(@()rmm(a,b,c,[],lat,bad),'mMJO:time');
%% Calibration and phase convention
p=randn(2,200); rot=[0 1;1 0]; q=rot*p;
use=(1:200)<=150; q(:,~use)=99;
[r,Q]=rmm_align(p,q,use);
assert(norm(Q-rot)<1e-12 && norm(r-rot*p,'fro')<1e-10);
angles=-157.5:45:157.5;
[p,amp]=rmm_phase([cosd(angles) 0 nan -1;sind(angles) 0 1 0]);
assert(isequal(p(1:8),1:8) && all(isnan(p(9:10))) && p(11)==1);
assert(all(abs(amp(1:8)-1)<1e-12) && amp(9)==0 && isnan(amp(10)));
fprintf('All mMJO regression tests passed.\n');
end

function must_fail(f,id)
try
    f();
catch err
    assert(strcmp(err.identifier,id),err.message);
    return
end
error('An expected error did not occur.')
end
