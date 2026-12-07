clc,clear,close all;


%main paramerters
dt=0.0005;    %step -> Fs = 1000 Hz
fm=50;       %hz
t= 0:dt:5; %time

%     main signal
m=cos(2*pi*fm*t); % signal m(t)

[f1_m, f2_m, BW_m]=signal(t,dt,m,[0 0.2],[-70 70]);

BW_m


%**********************DSB-SC**************************

fc=200;
wc=2*pi*fc;
c=cos(wc*t);
s_dsb = m.*c;
[f1_dsb, f2_dsb, BW_dsb]=signal(t,dt,s_dsb,[0 0.2],[-1000 1000]);

BW_dsb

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


