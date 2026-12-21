
clear all; clc

%% load data
[t_inj1p1,s_inj1p1] = ldf3('inj1_p1.txt');
[t_inj1p2,s_inj1p2] = ldf3('inj1_p2.txt');
[t_inj1p3,s_inj1p3] = ldf3('inj1_p3.txt');
[t_inj1p4,s_inj1p4] = ldf3('inj1_p4.txt');
[t_inj1p5,s_inj1p5] = ldf3('inj1_p5.txt');
[t_inj2p1,s_inj2p1] = ldf3('inj2_p1.txt');
[t_inj2p2,s_inj2p2] = ldf3('inj2_p2.txt');
[t_inj2p3,s_inj2p3] = ldf3('inj2_p3.txt');
[t_inj2p4,s_inj2p4] = ldf3('inj2_p4.txt');
[t_inj2p5,s_inj2p5] = ldf3('inj2_p5.txt');

[t_prp1p1,s_prp1p1] = ldf3('prp1_p1.txt');
[t_prp1p2,s_prp1p2] = ldf3('prp1_p2.txt');
[t_prp1p3,s_prp1p3] = ldf3('prp1_p3.txt');
[t_prp2p1,s_prp2p1] = ldf3('prp2_p1.txt');
[t_prp2p2,s_prp2p2] = ldf3('prp2_p2.txt');
[t_prp3p1,s_prp3p1] = ldf3('prp3_p1.txt');
[t_prp3p2,s_prp3p2] = ldf3('prp3_p2.txt');

t_inj = t_inj1p1;
t_mon = t_prp1p1;

% convert data to pressure head
s_inj1p1 = s_inj1p1*0.102;
s_inj1p2 = s_inj1p2*0.102;
s_inj1p3 = s_inj1p3*0.102;
s_inj1p4 = s_inj1p4*0.102;
s_inj1p5 = s_inj1p5*0.102;
s_inj2p1 = s_inj2p1*0.102;
s_inj2p2 = s_inj2p2*0.102;
s_inj2p3 = s_inj2p3*0.102;
s_inj2p4 = s_inj2p4*0.102;
s_inj2p5 = s_inj2p5*0.102;
s_prp1p1 = s_prp1p1*0.102;
s_prp1p2 = s_prp1p2*0.102;
s_prp1p3 = s_prp1p3*0.102;
s_prp2p1 = s_prp2p1*0.102;
s_prp2p2 = s_prp2p2*0.102;
s_prp3p1 = s_prp3p1*0.102;
s_prp3p2 = s_prp3p2*0.102;

%filter out BCs
idx = find(t_inj1p1<10000);
t_inj1p1 = t_inj1p1(idx);
s_inj1p1 = s_inj1p1(idx);
idx = find(t_inj1p2<10000);
t_inj1p2 = t_inj1p2(idx);
s_inj1p2 = s_inj1p2(idx);
idx = find(t_inj1p3<10000);
t_inj1p3 = t_inj1p3(idx);
s_inj1p3 = s_inj1p3(idx);
idx = find(t_inj1p4<10000);
t_inj1p4 = t_inj1p4(idx);
s_inj1p4 = s_inj1p4(idx);
idx = find(t_inj1p5<10000);
t_inj1p5 = t_inj1p5(idx);
s_inj1p5 = s_inj1p5(idx);
idx = find(t_inj2p1<10000);
t_inj2p1 = t_inj2p1(idx);
s_inj2p1 = s_inj2p1(idx);
idx = find(t_inj2p2<10000);
t_inj2p2 = t_inj2p2(idx);
s_inj2p2 = s_inj2p2(idx);
idx = find(t_inj2p3<10000);
t_inj2p3 = t_inj2p3(idx);
s_inj2p3 = s_inj2p3(idx);
idx = find(t_inj2p4<10000);
t_inj2p4 = t_inj2p4(idx);
s_inj2p4 = s_inj2p4(idx);
idx = find(t_inj2p5<10000);
t_inj2p5 = t_inj2p5(idx);
s_inj2p5 = s_inj2p5(idx);

idx = find(t_prp1p1<10000);
t_prp1p1 = t_prp1p1(idx);
s_prp1p1 = s_prp1p1(idx);
idx = find(t_prp1p2<10000);
t_prp1p2 = t_prp1p2(idx);
s_prp1p2 = s_prp1p2(idx);
idx = find(t_prp1p3<10000);
t_prp1p3 = t_prp1p3(idx);
s_prp1p3 = s_prp1p3(idx);
idx = find(t_prp2p1<10000);
t_prp2p1 = t_prp2p1(idx);
s_prp2p1 = s_prp2p1(idx);
idx = find(t_prp2p2<10000);
t_prp2p2 = t_prp2p2(idx);
s_prp2p2 = s_prp2p2(idx);
idx = find(t_prp3p1<10000);
t_prp3p1 = t_prp3p1(idx);
s_prp3p1 = s_prp3p1(idx);
idx = find(t_prp3p2<10000);
t_prp3p2 = t_prp3p2(idx);
s_prp3p2 = s_prp3p2(idx);

figure(1)
diagnostic(t_inj1p1,s_inj1p1)
figure(2)
loglog(t_inj1p1,s_inj1p1,'o'); hold on
loglog(t_inj2p4,s_inj2p4,'s'); hold on

%% computation

func = 'grf'; func = [func,'_dim']; % call GRF model
func_ths = 'ths'; func_ths = [func_ths,'_dim']; % call THS model
tc_inj = logspace(log10(t_inj(1)),log10(t_inj(end)),length(t_inj));
tc_mon = logspace(log10(t_mon(1)),log10(t_mon(end)),length(t_mon));


% inj1p1
r=0.074; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj1p1,s_inj1p1);
p = fit('grf',p,t_inj1p1,s_inj1p1);
s_inj1p1_comp = feval(func,p,t_inj1p1);

a_inj1p1=p(1); t0_inj1p1=p(2); n_inj1p1=p(3); % get model parameters
Tn_inj1p1 = log(10)*Q/4/pi/a_inj1p1; % Equivalent Cylindrical Transmissivity
Sn_inj1p1 = 2.2458394.*Tn_inj1p1*t0_inj1p1/rw.^2;

residual_inj1p1 = s_inj1p1-feval(func,p,t_inj1p1);
mr_inj1p1 = nanmean(residual_inj1p1);
sr_inj1p1 = 2*nanstd(residual_inj1p1);
rms_inj1p1 = sqrt(nanmean(residual_inj1p1.^2));

p_ths = ths_gss(t_inj1p1,s_inj1p1);
p_ths = fit('ths',p_ths,t_inj1p1,s_inj1p1);
s_inj1p1_comp_ths = feval(func_ths,p_ths,t_inj1p1);

a_ths_inj1p1=p_ths(1); t0_ths_inj1p1=p_ths(2);
T_inj1p1=0.1832339.*Q./a_ths_inj1p1;
S_inj1p1=2.2458394.*T_inj1p1*t0_ths_inj1p1/r.^2;
Ri_inj1p1=2*sqrt(T_inj1p1*t_inj1p1(end)/S_inj1p1);

residual_inj1p1_ths = s_inj1p1-feval(func_ths,p_ths,t_inj1p1);
mr_inj1p1_ths = nanmean(residual_inj1p1_ths);
sr_inj1p1_ths = 2*nanstd(residual_inj1p1_ths);
rms_inj1p1_ths = sqrt(nanmean(residual_inj1p1_ths.^2));

% inj1p2
r=6.0; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj1p2,s_inj1p2);
p = fit('grf',p,t_inj1p2,s_inj1p2);
s_inj1p2_comp = feval(func,p,t_inj1p2);

a_inj1p2=p(1); t0_inj1p2=p(2); n_inj1p2=p(3); % get model parameters
Tn_inj1p2 = log(10)*Q/4/pi/a_inj1p2; % Equivalent Cylindrical Transmissivity
Sn_inj1p2 = 2.2458394.*Tn_inj1p2*t0_inj1p2/rw.^2;

residual_inj1p2 = s_inj1p2-feval(func,p,t_inj1p2);
mr_inj1p2 = nanmean(residual_inj1p2);
sr_inj1p2 = 2*nanstd(residual_inj1p2);
rms_inj1p2 = sqrt(nanmean(residual_inj1p2.^2));

p_ths = ths_gss(t_inj1p2,s_inj1p2);
p_ths = fit('ths',p_ths,t_inj1p2,s_inj1p2);
s_inj1p2_comp_ths = feval(func_ths,p_ths,t_inj1p2);

a_ths_inj1p2=p_ths(1); t0_ths_inj1p2=p_ths(2);
T_inj1p2=0.1832339.*Q./a_ths_inj1p2;
S_inj1p2=2.2458394.*T_inj1p2*t0_ths_inj1p2/r.^2;
Ri_inj1p2=2*sqrt(T_inj1p2*t_inj1p2(end)/S_inj1p2);

residual_inj1p2_ths = s_inj1p2-feval(func_ths,p_ths,t_inj1p2);
mr_inj1p2_ths = nanmean(residual_inj1p2_ths);
sr_inj1p2_ths = 2*nanstd(residual_inj1p2_ths);
rms_inj1p2_ths = sqrt(nanmean(residual_inj1p2_ths.^2));

% inj1p3
r=10.0; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj1p3,s_inj1p3);
p = fit('grf',p,t_inj1p3,s_inj1p3);
s_inj1p3_comp = feval(func,p,t_inj1p3);

a_inj1p3=p(1); t0_inj1p3=p(2); n_inj1p3=p(3); % get model parameters
Tn_inj1p3 = log(10)*Q/4/pi/a_inj1p3; % Equivalent Cylindrical Transmissivity
Sn_inj1p3 = 2.2458394.*Tn_inj1p3*t0_inj1p3/rw.^2;

residual_inj1p3 = s_inj1p3-feval(func,p,t_inj1p3);
mr_inj1p3 = nanmean(residual_inj1p3);
sr_inj1p3 = 2*nanstd(residual_inj1p3);

rms_inj1p3 = sqrt(nanmean(residual_inj1p3.^2));
p_ths = ths_gss(t_inj1p3,s_inj1p3);
p_ths = fit('ths',p_ths,t_inj1p3,s_inj1p3);
s_inj1p3_comp_ths = feval(func_ths,p_ths,t_inj1p3);

a_ths_inj1p3=p_ths(1); t0_ths_inj1p3=p_ths(2);
T_inj1p3=0.1832339.*Q./a_ths_inj1p3;
S_inj1p3=2.2458394.*T_inj1p3*t0_ths_inj1p3/r.^2;
Ri_inj1p3=2*sqrt(T_inj1p3*t_inj1p3(end)/S_inj1p3);

residual_inj1p3_ths = s_inj1p3-feval(func_ths,p_ths,t_inj1p3);
mr_inj1p3_ths = nanmean(residual_inj1p3_ths);
sr_inj1p3_ths = 2*nanstd(residual_inj1p3_ths);
rms_inj1p3_ths = sqrt(nanmean(residual_inj1p3_ths.^2));

% inj1p4
r=13.5; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj1p4,s_inj1p4);
p = fit('grf',p,t_inj1p4,s_inj1p4);
s_inj1p4_comp = feval(func,p,t_inj1p4);

a_inj1p4=p(1); t0_inj1p4=p(2); n_inj1p4=p(3); % get model parameters
Tn_inj1p4 = log(10)*Q/4/pi/a_inj1p4; % Equivalent Cylindrical Transmissivity
Sn_inj1p4 = 2.2458394.*Tn_inj1p4*t0_inj1p4/rw.^2;

residual_inj1p4 = s_inj1p4-feval(func,p,t_inj1p4);
mr_inj1p4 = nanmean(residual_inj1p4);
sr_inj1p4 = 2*nanstd(residual_inj1p4);
rms_inj1p4 = sqrt(nanmean(residual_inj1p4.^2));

p_ths = ths_gss(t_inj1p4,s_inj1p4);
p_ths = fit('ths',p_ths,t_inj1p4,s_inj1p4);
s_inj1p4_comp_ths = feval(func_ths,p_ths,t_inj1p4);

a_ths_inj1p4=p_ths(1); t0_ths_inj1p4=p_ths(2);
T_inj1p4=0.1832339.*Q./a_ths_inj1p4;
S_inj1p4=2.2458394.*T_inj1p4*t0_ths_inj1p4/r.^2;
Ri_inj1p4=2*sqrt(T_inj1p4*t_inj1p4(end)/S_inj1p4);

residual_inj1p4_ths = s_inj1p4-feval(func_ths,p_ths,t_inj1p4);
mr_inj1p4_ths = nanmean(residual_inj1p4_ths);
sr_inj1p4_ths = 2*nanstd(residual_inj1p4_ths);
rms_inj1p4_ths = sqrt(nanmean(residual_inj1p4_ths.^2));

% inj1p5
r=18.5; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj1p5,s_inj1p5);
p = fit('grf',p,t_inj1p5,s_inj1p5);
s_inj1p5_comp = feval(func,p,t_inj1p5);

a_inj1p5=p(1); t0_inj1p5=p(2); n_inj1p5=p(3); % get model parameters
Tn_inj1p5 = log(10)*Q/4/pi/a_inj1p5; % Equivalent Cylindrical Transmissivity
Sn_inj1p5 = 2.2458394.*Tn_inj1p5*t0_inj1p5/rw.^2;

residual_inj1p5 = s_inj1p5-feval(func,p,t_inj1p5);
mr_inj1p5 = nanmean(residual_inj1p5);
sr_inj1p5 = 2*nanstd(residual_inj1p5);
rms_inj1p5 = sqrt(nanmean(residual_inj1p5.^2));

p_ths = ths_gss(t_inj1p5,s_inj1p5);
p_ths = fit('ths',p_ths,t_inj1p5,s_inj1p5);
s_inj1p5_comp_ths = feval(func_ths,p_ths,t_inj1p5);

a_ths_inj1p5=p_ths(1); t0_ths_inj1p5=p_ths(2);
T_inj1p5=0.1832339.*Q./a_ths_inj1p5;
S_inj1p5=2.2458394.*T_inj1p5*t0_ths_inj1p5/r.^2;
Ri_inj1p5=2*sqrt(T_inj1p5*t_inj1p5(end)/S_inj1p5);

residual_inj1p5_ths = s_inj1p5-feval(func_ths,p_ths,t_inj1p5);
mr_inj1p5_ths = nanmean(residual_inj1p5_ths);
sr_inj1p5_ths = 2*nanstd(residual_inj1p5_ths);
rms_inj1p5_ths = sqrt(nanmean(residual_inj1p5_ths.^2));

% % inj2p1
% r=15.6; rw=0.074; Q = (200/1000/1000/60);
% grf_pre(r,rw);
% p = grf_gss(t_inj2p1,s_inj2p1);
% p = fit('grf',p,t_inj2p1,s_inj2p1);
% s_inj2p1_comp = feval(func,p,t_inj2p1);
% 
% a_inj2p1=p(1); t0_inj2p1=p(2); n_inj2p1=p(3); % get model parameters
% Tn_inj2p1 = log(10)*Q/4/pi/a_inj2p1; % Equivalent Cylindrical Transmissivity
% Sn_inj2p1 = 2.2458394.*Tn_inj2p1*t0_inj2p1/rw.^2;
% 
% residual_inj2p1 = s_inj2p1-feval(func,p,t_inj2p1);
% mr_inj2p1 = nanmean(residual_inj2p1);
% sr_inj2p1 = 2*nanstd(residual_inj2p1);
% rms_inj2p1 = sqrt(nanmean(residual_inj2p1.^2));
% 
% p_ths = ths_gss(t_inj2p1,s_inj2p1);
% p_ths = fit('ths',p_ths,t_inj2p1,s_inj2p1);
% s_inj2p1_comp_ths = feval(func_ths,p_ths,t_inj2p1);
% 
% a_ths_inj2p1=p_ths(1); t0_ths_inj2p1=p_ths(2);
% T_inj2p1=0.1832339.*Q./a_ths_inj2p1;
% S_inj2p1=2.2458394.*T_inj2p1*t0_ths_inj2p1/r.^2;
% Ri_inj2p1=2*sqrt(T_inj2p1*t_inj2p1(end)/S_inj2p1);
% 
% residual_inj2p1_ths = s_inj2p1-feval(func_ths,p_ths,t_inj2p1);
% mr_inj2p1_ths = nanmean(residual_inj2p1_ths);
% sr_inj2p1_ths = 2*nanstd(residual_inj2p1_ths);
% rms_inj2p1_ths = sqrt(nanmean(residual_inj2p1_ths.^2));

% % inj2p2
% r=17.3; rw=0.074; Q = (200/1000/1000/60);
% grf_pre(r,rw);
% p = grf_gss(t_inj2p2,s_inj2p2);
% p = fit('grf',p,t_inj2p2,s_inj2p2);
% s_inj2p2_comp = feval(func,p,t_inj2p2);
% 
% a_inj2p2=p(1); t0_inj2p2=p(2); n_inj2p2=p(3); % get model parameters
% Tn_inj2p2 = log(10)*Q/4/pi/a_inj2p2; % Equivalent Cylindrical Transmissivity
% Sn_inj2p2 = 2.2458394.*Tn_inj2p2*t0_inj2p2/rw.^2;
% 
% residual_inj2p2 = s_inj2p2-feval(func,p,t_inj2p2);
% mr_inj2p2 = nanmean(residual_inj2p2);
% sr_inj2p2 = 2*nanstd(residual_inj2p2);
% rms_inj2p2 = sqrt(nanmean(residual_inj2p2.^2));
% 
% p_ths = ths_gss(t_inj2p2,s_inj2p2);
% p_ths = fit('ths',p_ths,t_inj2p2,s_inj2p2);
% s_inj2p2_comp_ths = feval(func_ths,p_ths,t_inj2p2);
% 
% a_ths_inj2p2=p_ths(1); t0_ths_inj2p2=p_ths(2);
% T_inj2p2=0.1832339.*Q./a_ths_inj2p2;
% S_inj2p2=2.2458394.*T_inj2p2*t0_ths_inj2p2/r.^2;
% Ri_inj2p2=2*sqrt(T_inj2p2*t_inj2p2(end)/S_inj2p2);
% 
% residual_inj2p2_ths = s_inj2p2-feval(func_ths,p_ths,t_inj2p2);
% mr_inj2p2_ths = nanmean(residual_inj2p2_ths);
% sr_inj2p2_ths = 2*nanstd(residual_inj2p2_ths);
% rms_inj2p2_ths = sqrt(nanmean(residual_inj2p2_ths.^2));

% inj2p3
r=19.3; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj2p3,s_inj2p3);
p = fit('grf',p,t_inj2p3,s_inj2p3);
s_inj2p3_comp = feval(func,p,t_inj2p3);

a_inj2p3=p(1); t0_inj2p3=p(2); n_inj2p3=p(3); % get model parameters
Tn_inj2p3 = log(10)*Q/4/pi/a_inj2p3; % Equivalent Cylindrical Transmissivity
Sn_inj2p3 = 2.2458394.*Tn_inj2p3*t0_inj2p3/rw.^2;

residual_inj2p3 = s_inj2p3-feval(func,p,t_inj2p3);
mr_inj2p3 = nanmean(residual_inj2p3);
sr_inj2p3 = 2*nanstd(residual_inj2p3);
rms_inj2p3 = sqrt(nanmean(residual_inj2p3.^2));

p_ths = ths_gss(t_inj2p3,s_inj2p3);
p_ths = fit('ths',p_ths,t_inj2p3,s_inj2p3);
s_inj2p3_comp_ths = feval(func_ths,p_ths,t_inj2p3);

a_ths_inj2p3=p_ths(1); t0_ths_inj2p3=p_ths(2);
T_inj2p3=0.1832339.*Q./a_ths_inj2p3;
S_inj2p3=2.2458394.*T_inj2p3*t0_ths_inj2p3/r.^2;
Ri_inj2p3=2*sqrt(T_inj2p3*t_inj2p3(end)/S_inj2p3);

residual_inj2p3_ths = s_inj2p3-feval(func_ths,p_ths,t_inj2p3);
mr_inj2p3_ths = nanmean(residual_inj2p3_ths);
sr_inj2p3_ths = 2*nanstd(residual_inj2p3_ths);
rms_inj2p3_ths = sqrt(nanmean(residual_inj2p3_ths.^2));

% inj2p4
r=21.9; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj2p4,s_inj2p4);
p = fit('grf',p,t_inj2p4,s_inj2p4);
s_inj2p4_comp = feval(func,p,t_inj2p4);

a_inj2p4=p(1); t0_inj2p4=p(2); n_inj2p4=p(3); % get model parameters
Tn_inj2p4 = log(10)*Q/4/pi/a_inj2p4; % Equivalent Cylindrical Transmissivity
Sn_inj2p4 = 2.2458394.*Tn_inj2p4*t0_inj2p4/rw.^2;

residual_inj2p4 = s_inj2p4-feval(func,p,t_inj2p4);
mr_inj2p4 = nanmean(residual_inj2p4);
sr_inj2p4 = 2*nanstd(residual_inj2p4);
rms_inj2p4 = sqrt(nanmean(residual_inj2p4.^2));

p_ths = ths_gss(t_inj2p4,s_inj2p4);
p_ths = fit('ths',p_ths,t_inj2p4,s_inj2p4);
s_inj2p4_comp_ths = feval(func_ths,p_ths,t_inj2p4);

a_ths_inj2p4=p_ths(1); t0_ths_inj2p4=p_ths(2);
T_inj2p4=0.1832339.*Q./a_ths_inj2p4;
S_inj2p4=2.2458394.*T_inj2p4*t0_ths_inj2p4/r.^2;
Ri_inj2p4=2*sqrt(T_inj2p4*t_inj2p4(end)/S_inj2p4);

residual_inj2p4_ths = s_inj2p4-feval(func_ths,p_ths,t_inj2p4);
mr_inj2p4_ths = nanmean(residual_inj2p4_ths);
sr_inj2p4_ths = 2*nanstd(residual_inj2p4_ths);
rms_inj2p4_ths = sqrt(nanmean(residual_inj2p4_ths.^2));

% inj2p5
r=25.3; rw=0.074; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_inj2p5,s_inj2p5);
p = fit('grf',p,t_inj2p5,s_inj2p5);
s_inj2p5_comp = feval(func,p,t_inj2p5);

a_inj2p5=p(1); t0_inj2p5=p(2); n_inj2p5=p(3); % get model parameters
Tn_inj2p5 = log(10)*Q/4/pi/a_inj2p5; % Equivalent Cylindrical Transmissivity
Sn_inj2p5 = 2.2458394.*Tn_inj2p5*t0_inj2p5/rw.^2;

residual_inj2p5 = s_inj2p5-feval(func,p,t_inj2p5);
mr_inj2p5 = nanmean(residual_inj2p5);
sr_inj2p5 = 2*nanstd(residual_inj2p5);
rms_inj2p5 = sqrt(nanmean(residual_inj2p5.^2));

p_ths = ths_gss(t_inj2p5,s_inj2p5);
p_ths = fit('ths',p_ths,t_inj2p5,s_inj2p5);
s_inj2p5_comp_ths = feval(func_ths,p_ths,t_inj2p5);

a_ths_inj2p5=p_ths(1); t0_ths_inj2p5=p_ths(2);
T_inj2p5=0.1832339.*Q./a_ths_inj2p5;
S_inj2p5=2.2458394.*T_inj2p5*t0_ths_inj2p5/r.^2;
Ri_inj2p5=2*sqrt(T_inj2p5*t_inj2p5(end)/S_inj2p5);

residual_inj2p5_ths = s_inj2p5-feval(func_ths,p_ths,t_inj2p5);
mr_inj2p5_ths = nanmean(residual_inj2p5_ths);
sr_inj2p5_ths = 2*nanstd(residual_inj2p5_ths);
rms_inj2p5_ths = sqrt(nanmean(residual_inj2p5_ths.^2));

% prp1p1
r=11.1; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp1p1,s_prp1p1);
p = fit('grf',p,t_prp1p1,s_prp1p1);
s_prp1p1_comp = feval(func,p,t_prp1p1);

a_prp1p1=p(1); t0_prp1p1=p(2); n_prp1p1=p(3); % get model parameters
Tn_prp1p1 = log(10)*Q/4/pi/a_prp1p1; % Equivalent Cylindrical Transmissivity
Sn_prp1p1 = 2.2458394.*Tn_prp1p1*t0_prp1p1/rw.^2;

residual_prp1p1 = s_prp1p1-feval(func,p,t_prp1p1);
mr_prp1p1 = nanmean(residual_prp1p1);
sr_prp1p1 = 2*nanstd(residual_prp1p1);
rms_prp1p1 = sqrt(nanmean(residual_prp1p1.^2));

p_ths = ths_gss(t_prp1p1,s_prp1p1);
p_ths = fit('ths',p_ths,t_prp1p1,s_prp1p1);
s_prp1p1_comp_ths = feval(func_ths,p_ths,t_prp1p1);

a_ths_prp1p1=p_ths(1); t0_ths_prp1p1=p_ths(2);
T_prp1p1=0.1832339.*Q./a_ths_prp1p1;
S_prp1p1=2.2458394.*T_prp1p1*t0_ths_prp1p1/r.^2;
Ri_prp1p1=2*sqrt(T_prp1p1*t_prp1p1(end)/S_prp1p1);

residual_prp1p1_ths = s_prp1p1-feval(func_ths,p_ths,t_prp1p1);
mr_prp1p1_ths = nanmean(residual_prp1p1_ths);
sr_prp1p1_ths = 2*nanstd(residual_prp1p1_ths);
rms_prp1p1_ths = sqrt(nanmean(residual_prp1p1_ths.^2));

% prp1p2
r=14.2; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp1p2,s_prp1p2);
p = fit('grf',p,t_prp1p2,s_prp1p2);
s_prp1p2_comp = feval(func,p,t_prp1p2);

a_prp1p2=p(1); t0_prp1p2=p(2); n_prp1p2=p(3); % get model parameters
Tn_prp1p2 = log(10)*Q/4/pi/a_prp1p2; % Equivalent Cylindrical Transmissivity
Sn_prp1p2 = 2.2458394.*Tn_prp1p2*t0_prp1p2/rw.^2;

residual_prp1p2 = s_prp1p2-feval(func,p,t_prp1p2);
mr_prp1p2 = nanmean(residual_prp1p2);
sr_prp1p2 = 2*nanstd(residual_prp1p2);
rms_prp1p2 = sqrt(nanmean(residual_prp1p2.^2));

p_ths = ths_gss(t_prp1p2,s_prp1p2);
p_ths = fit('ths',p_ths,t_prp1p2,s_prp1p2);
s_prp1p2_comp_ths = feval(func_ths,p_ths,t_prp1p2);

a_ths_prp1p2=p_ths(1); t0_ths_prp1p2=p_ths(2);
T_prp1p2=0.1832339.*Q./a_ths_prp1p2;
S_prp1p2=2.2458394.*T_prp1p2*t0_ths_prp1p2/r.^2;
Ri_prp1p2=2*sqrt(T_prp1p2*t_prp1p2(end)/S_prp1p2);

residual_prp1p2_ths = s_prp1p2-feval(func_ths,p_ths,t_prp1p2);
mr_prp1p2_ths = nanmean(residual_prp1p2_ths);
sr_prp1p2_ths = 2*nanstd(residual_prp1p2_ths);
rms_prp1p2_ths = sqrt(nanmean(residual_prp1p2_ths.^2));

% prp1p3
r=18.7; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp1p3,s_prp1p3);
p = fit('grf',p,t_prp1p3,s_prp1p3);
s_prp1p3_comp = feval(func,p,t_prp1p3);

a_prp1p3=p(1); t0_prp1p3=p(2); n_prp1p3=p(3); % get model parameters
Tn_prp1p3 = log(10)*Q/4/pi/a_prp1p3; % Equivalent Cylindrical Transmissivity
Sn_prp1p3 = 2.2458394.*Tn_prp1p3*t0_prp1p3/rw.^2;

residual_prp1p3 = s_prp1p3-feval(func,p,t_prp1p3);
mr_prp1p3 = nanmean(residual_prp1p3);
sr_prp1p3 = 2*nanstd(residual_prp1p3);
rms_prp1p3 = sqrt(nanmean(residual_prp1p3.^2));

p_ths = ths_gss(t_prp1p3,s_prp1p3);
p_ths = fit('ths',p_ths,t_prp1p3,s_prp1p3);
s_prp1p3_comp_ths = feval(func_ths,p_ths,t_prp1p3);

a_ths_prp1p3=p_ths(1); t0_ths_prp1p3=p_ths(2);
T_prp1p3=0.1832339.*Q./a_ths_prp1p3;
S_prp1p3=2.2458394.*T_prp1p3*t0_ths_prp1p3/r.^2;
Ri_prp1p3=2*sqrt(T_prp1p3*t_prp1p3(end)/S_prp1p3);

residual_prp1p3_ths = s_prp1p3-feval(func_ths,p_ths,t_prp1p3);
mr_prp1p3_ths = nanmean(residual_prp1p3_ths);
sr_prp1p3_ths = 2*nanstd(residual_prp1p3_ths);
rms_prp1p3_ths = sqrt(nanmean(residual_prp1p3_ths.^2));

% prp2p1
r=8.7; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp2p1,s_prp2p1);
p = fit('grf',p,t_prp2p1,s_prp2p1);
s_prp2p1_comp = feval(func,p,t_prp2p1);

a_prp2p1=p(1); t0_prp2p1=p(2); n_prp2p1=p(3); % get model parameters
Tn_prp2p1 = log(10)*Q/4/pi/a_prp2p1; % Equivalent Cylindrical Transmissivity
Sn_prp2p1 = 2.2458394.*Tn_prp2p1*t0_prp2p1/rw.^2;

residual_prp2p1 = s_prp2p1-feval(func,p,t_prp2p1);
mr_prp2p1 = nanmean(residual_prp2p1);
sr_prp2p1 = 2*nanstd(residual_prp2p1);
rms_prp2p1 = sqrt(nanmean(residual_prp2p1.^2));

p_ths = ths_gss(t_prp2p1,s_prp2p1);
p_ths = fit('ths',p_ths,t_prp2p1,s_prp2p1);
s_prp2p1_comp_ths = feval(func_ths,p_ths,t_prp2p1);

a_ths_prp2p1=p_ths(1); t0_ths_prp2p1=p_ths(2);
T_prp2p1=0.1832339.*Q./a_ths_prp2p1;
S_prp2p1=2.2458394.*T_prp2p1*t0_ths_prp2p1/r.^2;
Ri_prp2p1=2*sqrt(T_prp2p1*t_prp2p1(end)/S_prp2p1);

residual_prp2p1_ths = s_prp2p1-feval(func_ths,p_ths,t_prp2p1);
mr_prp2p1_ths = nanmean(residual_prp2p1_ths);
sr_prp2p1_ths = 2*nanstd(residual_prp2p1_ths);
rms_prp2p1_ths = sqrt(nanmean(residual_prp2p1_ths.^2));

% prp2p2
r=18.3; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp2p2,s_prp2p2);
p = fit('grf',p,t_prp2p2,s_prp2p2);
s_prp2p2_comp = feval(func,p,t_prp2p2);

a_prp2p2=p(1); t0_prp2p2=p(2); n_prp2p2=p(3); % get model parameters
Tn_prp2p2 = log(10)*Q/4/pi/a_prp2p2; % Equivalent Cylindrical Transmissivity
Sn_prp2p2 = 2.2458394.*Tn_prp2p2*t0_prp2p2/rw.^2;

residual_prp2p2 = s_prp2p2-feval(func,p,t_prp2p2);
mr_prp2p2 = nanmean(residual_prp2p2);
sr_prp2p2 = 2*nanstd(residual_prp2p2);
rms_prp2p2 = sqrt(nanmean(residual_prp2p2.^2));

p_ths = ths_gss(t_prp2p2,s_prp2p2);
p_ths = fit('ths',p_ths,t_prp2p2,s_prp2p2);
s_prp2p2_comp_ths = feval(func_ths,p_ths,t_prp2p2);

a_ths_prp2p2=p_ths(1); t0_ths_prp2p2=p_ths(2);
T_prp2p2=0.1832339.*Q./a_ths_prp2p2;
S_prp2p2=2.2458394.*T_prp2p2*t0_ths_prp2p2/r.^2;
Ri_prp2p2=2*sqrt(T_prp2p2*t_prp2p2(end)/S_prp2p2);

residual_prp2p2_ths = s_prp2p2-feval(func_ths,p_ths,t_prp2p2);
mr_prp2p2_ths = nanmean(residual_prp2p2_ths);
sr_prp2p2_ths = 2*nanstd(residual_prp2p2_ths);
rms_prp2p2_ths = sqrt(nanmean(residual_prp2p2_ths.^2));

% prp3p1
r=21.8; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp3p1,s_prp3p1);
p = fit('grf',p,t_prp3p1,s_prp3p1);
s_prp3p1_comp = feval(func,p,t_prp3p1);

a_prp3p1=p(1); t0_prp3p1=p(2); n_prp3p1=p(3); % get model parameters
Tn_prp3p1 = log(10)*Q/4/pi/a_prp3p1; % Equivalent Cylindrical Transmissivity
Sn_prp3p1 = 2.2458394.*Tn_prp3p1*t0_prp3p1/rw.^2;

residual_prp3p1 = s_prp3p1-feval(func,p,t_prp3p1);
mr_prp3p1 = nanmean(residual_prp3p1);
sr_prp3p1 = 2*nanstd(residual_prp3p1);
rms_prp3p1 = sqrt(nanmean(residual_prp3p1.^2));

p_ths = ths_gss(t_prp3p1,s_prp3p1);
p_ths = fit('ths',p_ths,t_prp3p1,s_prp3p1);
s_prp3p1_comp_ths = feval(func_ths,p_ths,t_prp3p1);

a_ths_prp3p1=p_ths(1); t0_ths_prp3p1=p_ths(2);
T_prp3p1=0.1832339.*Q./a_ths_prp3p1;
S_prp3p1=2.2458394.*T_prp3p1*t0_ths_prp3p1/r.^2;
Ri_prp3p1=2*sqrt(T_prp3p1*t_prp3p1(end)/S_prp3p1);

residual_prp3p1_ths = s_prp3p1-feval(func_ths,p_ths,t_prp3p1);
mr_prp3p1_ths = nanmean(residual_prp3p1_ths);
sr_prp3p1_ths = 2*nanstd(residual_prp3p1_ths);
rms_prp3p1_ths = sqrt(nanmean(residual_prp3p1_ths.^2));

% prp3p2
r=27.2; rw=0.065; Q = (200/1000/1000/60);
grf_pre(r,rw);
p = grf_gss(t_prp3p2,s_prp3p2);
p = fit('grf',p,t_prp3p2,s_prp3p2);
s_prp3p2_comp = feval(func,p,t_prp3p2);

a_prp3p2=p(1); t0_prp3p2=p(2); n_prp3p2=p(3); % get model parameters
Tn_prp3p2 = log(10)*Q/4/pi/a_prp3p2; % Equivalent Cylindrical Transmissivity
Sn_prp3p2 = 2.2458394.*Tn_prp3p2*t0_prp3p2/rw.^2;

residual_prp3p2 = s_prp3p2-feval(func,p,t_prp3p2);
mr_prp3p2 = nanmean(residual_prp3p2);
sr_prp3p2 = 2*nanstd(residual_prp3p2);
rms_prp3p2 = sqrt(nanmean(residual_prp3p2.^2));

p_ths = ths_gss(t_prp3p2,s_prp3p2);
p_ths = fit('ths',p_ths,t_prp3p2,s_prp3p2);
s_prp3p2_comp_ths = feval(func_ths,p_ths,t_prp3p2);

a_ths_prp3p2=p_ths(1); t0_ths_prp3p2=p_ths(2);
T_prp3p2=0.1832339.*Q./a_ths_prp3p2;
S_prp3p2=2.2458394.*T_prp3p2*t0_ths_prp3p2/r.^2;
Ri_prp3p2=2*sqrt(T_prp3p2*t_prp3p2(end)/S_prp3p2);

residual_prp3p2_ths = s_prp3p2-feval(func_ths,p_ths,t_prp3p2);
mr_prp3p2_ths = nanmean(residual_prp3p2_ths);
sr_prp3p2_ths = 2*nanstd(residual_prp3p2_ths);
rms_prp3p2_ths = sqrt(nanmean(residual_prp3p2_ths.^2));
