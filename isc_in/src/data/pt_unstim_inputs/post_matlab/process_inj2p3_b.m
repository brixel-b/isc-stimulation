% pt_inj1p2_a
clear all; clc

cd('z:\Brixel\Research\Analysis\0 Hydrotesting_Jan&Mar2017\_python\postHS_pt\_dp input\inj2p3')

% load pulse test data and define test parameters
[t,s] = ldf2('pt_inj2p3_b.txt');
rw=0.073; Ceff=7.2e-10; Vs=6.03e-2; 

%t(2) = [];
%s(2) = [];
%t(2) = [];
%s(2) = [];

% data interpretation
%p = nsl_gss(t,s); % 1st guesses for Cd and t0
%p = fit('nsl',p,t,s); % Optimization of Cd and t0

[ts,ss] = hysampling(t,s,30,'log','interp');
ts = ts(1:29);
ss = ss(1:29);
p = nsl_gss(ts,ss); % 1st guesses for Cd and t0
p = fit('nsl',p,ts,ss); % Optimization of Cd and t0

% compute drawdown
func='nsl'; func=[func,'_dim']; % Call Neuzil function
[t,s]=hyclean(t,s); % Keep only positive time
tc=logspace(log10(t(1)),log10(t(end)),length(t)); % Define regular points to plot the calculated drawdown
sc=feval(func,p,tc); % Compute the drawdown with the model

% compute field data and model derivatives
[tc,sc]=hyclean(tc,sc); % Keep only positive drawdown
[td,sd]=ldiffs(t,-s,30); % Calculate the derivative of the data
[td,sd]=hyclean(td,sd); % Keep only positive derivatives
[tdc,sdc]=ldiff(tc,-sc); % Compute the derivative of the model
[tdc,sdc]=hyclean(tdc,sdc); % Keep only positive derivatives

% visualization
figure(1)
nsl_rpt(p,t,s,[Ceff,Vs,rw])

semilogx(t,s,'o'); hold on
semilogx(td,sd,'+')
semilogx(tc,sc)
semilogx(tdc,sdc)

