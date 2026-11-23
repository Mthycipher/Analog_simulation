clc,clear,close all;

dt=0.0005;    %step -> Fs = 1000 Hz
fm=50;       %hz
t= 0:dt:5; %time

m=cos(2*pi*fm*t);

% signal m(t)
figure(1);
plot(t,m,'b')
title("m(t) signal");
xlabel("time (sec)");


L=length(m);    %no of samples
Fs=mean(diff(t)); %rate sampling bins
fs= (-L/2 : (L/2)-1)*Fs/L;  %here 

M= fftshift(fft(m)); 
M_norm=abs(M/L) ;%mag of m signal
figure(2);
stem(fs,M_norm)  
%xlim(-100 100);
xlabel("Frequency (Hz)");
ylabel("|M(f)|");
