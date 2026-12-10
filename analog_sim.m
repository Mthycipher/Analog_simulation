clc,clear,close all;

%main paramerters
dt=0.0005;    %step -> Fs = 2000 Hz
fm=20;       %hz
t= 0:dt:5-dt; %time


%     main signal
m=cos(2*pi*fm*t); % signal m(t)
m(t ==0) = 0;  %bec t=5 not included
N=11*length(m);
Fs=1/dt;  %no of samples
fs = (-N/2 : (N/2)-1)*Fs/N; 

M_num=centerfft(m,dt,N);
BW_m =BW(fs,M_num,'bb')
% analytic
% M(f) = 2.5 * exp(-j*5*pi*f) * [sinc(5*(f-20)) + sinc(5*(f+20))]
M_ana = 2.5 * exp(-1j * 5 * pi * fs) .* (sinc(5*(fs - fm))...
    + sinc(5*(fs + fm)));

%time domain
figure('Name',"m(t)"); 
plot(t,m,'b');
xlim([-0.5 5.5]);
title(" the m signal ");
xlabel("time (sec)");


%frequency domain
figure('Name',"M(f)");
plot(fs,abs(M_num),'b') ; 
hold on
plot(fs,abs(M_ana),'r--') ; 
xlim([-40 40]);
title("the M signal")
xlabel("Frequency (Hz)");
ylabel("|M(f)|");
legend('numerical','analytical')


%**********************DSB-SC**************************

fc=200;
wc=2*pi*fc;
c=cos(wc*t);
s_dsb = m.*c;
S_dsb=centerfft(s_dsb,L);
BW_dsb =BW(fs,S_dsb)

%time domain
figure('Name',"s_DSB(t)"); 
plot(t,s_dsb,'b');
xlim([0 0.5]);
title(" the s_DSB signal ");
xlabel("time (sec)");


%frequency domain
figure('Name',"S_DSB(f)");
stem(fs,S_dsb) ; 
xlim([-250 250]);
title("the S_DSB signal")
xlabel("Frequency (Hz)");
ylabel("|S_DSB(f)|");

%{
% demodulation
%Lowpass filter
    
    
theta = [0,pi/3,pi/6,pi/2];

for i = 1:4
c_prime =cos(wc*t+theta(i));
s_dem=c_prime.*s_dsb;
[f1_dsb_dem(i), f2_dsb_dem(i), BW_dsb_dem(i),f,M]=signal(t,dt,s_dem,[0 0.3],[-1000 1000]);
% DIDN'T fix yet ,there is a naming problem
M(abs(f)>50);
end
%}

