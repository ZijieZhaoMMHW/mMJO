function results=case_dynamo_2011(out_dir)
% Reconstruct the 2011 MJO from NOAA fields and compare with the BoM record.
here=fileparts(mfilename('fullpath'));
addpath(fileparts(here));
if nargin==0
    out_dir=fullfile(here,'results');
end
if ~exist(out_dir,'dir')
    mkdir(out_dir);
end
s=load(fullfile(here,'case_data.mat'));
base=s.time<datenum(2011,1,1);
[PCs,~,Ds,info]=rmm(s.olr,s.u200,s.u850,s.enso,s.lat,s.time,base);
[RMMs,Q]=rmm_align(PCs,s.bom,info.fit);
[phase,amplitude]=rmm_phase(RMMs);
% Independent check of phase convention against the published octants.
[p_ref,a_ref]=rmm_phase(s.bom);
assert(all(p_ref(:)==s.bom_phase(:)));
% Published components and amplitudes are rounded separately.
assert(max(abs(a_ref(:)-s.bom_amplitude(:)))<2e-5);
%% Verify all 365 days of the projection year
ix=find(~base);
assert(numel(ix)==365 && all(info.valid(ix)));
me=RMMs(:,ix);
ref=s.bom(:,ix);
r=nan(2,1);
for i=1:2
    C=corrcoef(me(i,:),ref(i,:));
    r(i)=C(1,2);
end
rmse=sqrt(mean((me-ref).^2,2));
bc=sum(me(:).*ref(:))/(norm(me(:))*norm(ref(:)));
brmse=sqrt(mean(sum((me-ref).^2,1)));
active=amplitude(ix)'>=1 & s.bom_amplitude(ix)>=1;
same=nnz(phase(ix(active))'==s.bom_phase(ix(active)));
fprintf('2011 component r = %.4f, %.4f; RMSE = %.4f, %.4f\n',r,rmse);
fprintf('Bivariate correlation = %.4f; bivariate RMSE = %.4f\n',bc,brmse);
fprintf('Same octant on jointly active days = %d / %d\n',same,nnz(active));
date=datetime(s.time(ix),'ConvertFrom','datenum','Format','yyyy-MM-dd');
daily=table(date,me(1,:)',me(2,:)',amplitude(ix)',phase(ix)',...
    ref(1,:)',ref(2,:)',s.bom_amplitude(ix),s.bom_phase(ix),...
    'VariableNames',{'date','RMM1','RMM2','amplitude','phase',...
    'BoM_RMM1','BoM_RMM2','BoM_amplitude','BoM_phase'});
writetable(daily,fullfile(out_dir,'rmm_2011.csv'));
results=struct('r',r,'rmse',rmse,'bivariate_r',bc,'bivariate_rmse',brmse,...
    'phase_agreement',same,'jointly_active',nnz(active),'Ds',Ds,...
    'field_scale',info.field_scale,'Q',Q,'training_days',nnz(info.fit));
save(fullfile(out_dir,'validation.mat'),'results');
%% Late 2011 during the DYNAMO field campaign
% Show the two component series over three months and the November trajectory.
figure('Color','w','Position',[80 80 1010 520]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
a=nexttile(1,[2 1]);
hold(a,'on');
th=linspace(0,2*pi,180);
L=ceil(max(max(abs([me(:,month(date)==11),ref(:,month(date)==11)]))));
L=max(3,L);
for ang=0:45:135
    plot([-L L]*cosd(ang)*1.5,[-L L]*sind(ang)*1.5,'-','Color',[.87 .87 .87],...
        'HandleVisibility','off');
end
plot(cos(th),sin(th),'Color',[.65 .65 .65],'HandleVisibility','off');
for k=1:8
    ang=(k-1)*45-157.5;
    text(.89*L*cosd(ang),.89*L*sind(ang),num2str(k),'Color',[.52 .52 .52],...
        'HorizontalAlignment','center');
end
col=[.08 .34 .59;.76 .30 .11];
nov=month(date)==11;
x=me(:,nov);
y=ref(:,nov);
p1=plot(x(1,:),x(2,:),'-','Color',col(1,:),'LineWidth',1.8);
p2=plot(y(1,:),y(2,:),'--','Color',col(2,:),'LineWidth',1.5);
for j=[1 10 20 30]
    plot(x(1,j),x(2,j),'o','Color',col(1,:),'MarkerFaceColor','w','MarkerSize',4);
    text(x(1,j)+.06,x(2,j)+.08,num2str(j),'FontSize',8,'Color',col(1,:));
end
axis equal; xlim([-L L]); ylim([-L L]); box on
xlabel('RMM1'); ylabel('RMM2'); title('November 2011');
legend([p1 p2],{'mMJO','BoM'},'Location','southoutside','Orientation','horizontal');
event=month(date)>=10;
for i=1:2
    nexttile(2*i); hold on
    plot(date(event),me(i,event),'-','Color',col(1,:),'LineWidth',1.6);
    plot(date(event),ref(i,event),'--','Color',col(2,:),'LineWidth',1.4);
    yline(0,'Color',[.75 .75 .75]); grid on; box on
    xlim([date(find(event,1)) date(end)]); ylabel(['RMM' num2str(i)]);
    xtickformat('MMM dd');
    if i==1
        title('October to December 2011');
    end
end
exportgraphics(gcf,fullfile(out_dir,'dynamo_2011.png'),'Resolution',300);
end
