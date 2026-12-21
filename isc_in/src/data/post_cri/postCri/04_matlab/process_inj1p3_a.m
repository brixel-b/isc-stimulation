
clear all; clc

%% load data
[t_inj1p5,s_inj1p5] = loadf('inj1_p5.txt');
[t_inj2p3,s_inj2p3] = loadf('inj2_p3.txt');
[t_inj2p5,s_inj2p5] = loadf('inj2_p5.txt');

t_inj = t_inj1p5;

% convert data to pressure head
s_inj1p5 = s_inj1p5*0.102;
s_inj2p3 = s_inj2p3*0.102;
s_inj2p5 = s_inj2p5*0.102;


%% computation

func = 'grf'; func = [func,'_dim']; % call GRF model
func_ths = 'ths'; func_ths = [func_ths,'_dim']; % call THS model
tc_inj = logspace(log10(t_inj(1)),log10(t_inj(end)),length(t_inj));

% inj1p5
r=8.5; rw=0.074; Q = (50/1000/1000/60);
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

% inj2p3
r=12.3; rw=0.074; Q = (50/1000/1000/60);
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

% inj2p5
r=16.0; rw=0.074; Q = (50/1000/1000/60);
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
