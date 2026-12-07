function [f1,f2,BW,fs,M_norm]= signal(t,dt,m,t_lim,f_lim)

%inputs
% time ->t
% time sampling ->dt
% signal ->m
%t_lim ,f_lim optinal
%outputs
% signal with time ->f1
% signal with frequency ->f2
% bandwidth ->BW

sig_name = inputname(3);
sig_name =regexprep(sig_name,'_([^_]+)','_{$1}');
Fs=1/dt;
L=length(m);    %no of samples
fs = (-L/2 : (L/2)-1)*Fs/L;  %here 

%fourier
M= fftshift(fft(m)); 
M_norm=abs(M/L) ;%mag of m signal
%Bandwidth
therehold=0.01*max(m);
index=find(fs>=0 & M_norm>=therehold);
f_low  = min(fs(index));
f_high = max(fs(index));
BW = f_high - f_low;


%time domain
figure('Name',sig_name+"(time)"); 
f1 = plot(t,m,'b');
title(" the "+sig_name+"signal ");
xlabel("time (sec)");
if (~isempty(t_lim))
  xlim(t_lim);
end

%frequency domain
figure('Visible','off','Name',sig_name+"(freq)");
f2 = stem(fs,M_norm) ; 
title("the"+upper(sig_name)+" signal")
xlabel("Frequency (Hz)");
ylabel(upper(sig_name)+ "|(f)|");
if (~isempty(f_lim))
  xlim(f_lim);
end

end
