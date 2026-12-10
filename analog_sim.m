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
BW_m =BW(fs,M_num,'bb');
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
ylabel('Amplitude (V)')


%frequency domain
figure('Name',"M(f)");
plot(fs,abs(M_num),'b') ; 
hold on
plot(fs,abs(M_ana),'Color', '#D95319') ; 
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
S_dsb=centerfft(s_dsb,dt,N);
BW_dsb =BW(fs,S_dsb,'bp');

%time domain
figure('Name',"s_{DSB}(t)"); 
plot(t,s_dsb,'b');
xlim([0 0.5]);
title(" the s_{DSB} signal ");
xlabel("time (sec)");
ylabel('Amplitude')


%frequency domain
figure('Name',"S_{DSB}(f)");
plot(fs,abs(S_dsb)) ; 
xlim([-250 250]);
title("the S_{DSB} signal")
xlabel("Frequency (Hz)");
ylabel("|S_{DSB}(f)|");

%Lowpass filter
lpf(abs(fs)>50)=0;
lpf(abs(fs)<=50)=1;
% demodulation

 theta = [0,pi/6,pi/3,pi/2];

S_filter = zeros(4,N);
for i = 1:4
c_prime =2*cos(wc*t+theta(i));
s_dem=c_prime.*s_dsb;
S_dem= centerfft(s_dem,dt,N);
S_filter(i,:)=S_dem.*lpf;
end

%^^^^^^^^^^^^^^^^^^^^^^^^^^^demodulation graphs^^^^^^^^^^^^^^^^^^^^^^^^^^^

s_rev_dsb_full=real(ifft(ifftshift(S_filter(1,:)/dt)));
s_rev_dsb=s_rev_dsb_full (1:length(m));

figure('Name',"demodu(t)");
plot(t,m,'b','LineWidth',1.7) ;
hold on
plot(t,s_rev_dsb,'LineWidth',1.2,'Color', '#D95319') ;  
xlabel('Time (s)');
ylabel('Amplitude');
title('DSB-SC Demodulation');
legend('Original message','Recovered message');



figure('Name',"demodu");
plot(fs,abs(S_filter(1,:)),'b') ; 
hold on
plot(fs,abs(M_num),'Color', '#D95319') ; 
xlim([-55 55]);
title("the demodulated S_{DSB} signal")
xlabel("Frequency (Hz)");
ylabel("|M(f)|");
legend('demodulated','original')


%phases

%with phase 30
figure('Name'," phases");
plot(fs,abs(M_num),'Color', '#D95319') 
hold on
plot(fs,abs(S_filter(2,:)),'r') ;
plot(fs,abs(S_filter(3,:)),'y') ;
plot(fs,abs(S_filter(4,:)),'g') ; 
xlim([-55 55]);
title("The DSB signal with phases ")
xlabel("Frequency (Hz)");
ylabel("|M(f)|");
legend('original','phase=\pi/6','phase= \pi/3','phase= \pi/2')


%**********************************SSB************************************
                        %BPF method

BPF=zeros(size(fs));
BPF(abs(fs)<=fc &abs(fs)>=fc-BW_m)=1;
SSB_filter= BPF.*S_dsb;
BW_filter =BW(fs,SSB_filter,'bp');
%inverse fourier
ssb_filter_full=real(ifft(ifftshift((SSB_filter/dt))));
ssb_filter= ssb_filter_full(1:length(m));


%SSB_filter time domain
figure('Name',"SSB phase(t)"); 
plot(t ,ssb_filter,'b');
title(" the SSB filter signal time domain ");
xlabel("time (sec)");
ylabel('Amplitude')


%SSB_filter frequency domain
figure('Name',"SSB phase(f)");
plot(fs,abs(SSB_filter),'m') ; 
xlim([-250 250]);
title("the SSB phase method signal frequency domain ")
xlabel("Frequency (Hz)");
ylabel("|SSB(f)|");



                % Hilbert Method
H=zeros(size(fs));
H(fs<0)=1*j;
H(fs>0)=-1*j;


mh_full=real(ifft(ifftshift(M_num.*H/dt)));
mh = mh_full(1:length(m));

ssb_hilbert=0.5*(m.*cos(wc*t)+mh.*sin(wc*t)); %for LSB SSB
SSB_hilbert=centerfft(ssb_hilbert,dt,N);
BW_hilb =BW(fs,SSB_hilbert,'bp');


%SSB_phase time domain
figure('Name',"SSB hilbert(t)"); 
plot(t,ssb_hilbert,'k');
title(" the SSB filter signal time domain ");
xlabel("time (sec)");
ylabel('Amplitude')



%SSB_phase frequency domain
figure('Name',"SSB hilbert (f)");
plot(fs,abs(SSB_hilbert),'Color', '#D95319' ) ; 
xlim([-250 250]);
title("the SSB filter method signal frequency domain ")
xlabel("Frequency (Hz)");
ylabel("|SSB(f)|");

%comparision
figure('Name',"SSB (f)");
plot(fs,abs(ssb_filter),'b') ; 
hold on
plot(fs,abs(ssb_hilbert),'Color', '#D95319',LineWidth=2) ; 
xlim([-250 250]);
title("the SSB filter method signal vs phase method frequency domain ")
xlabel("Time (s)");
ylabel("amplitude");
legend('filter','Hilbert')

figure('Name',"SSB (f)");
plot(fs,abs(SSB_filter),'b') ; 
hold on
plot(fs,abs(SSB_hilbert),'Color', '#D95319',LineWidth=2) ; 
xlim([-250 250]);
title("the SSB filter method signal vs phase method frequency domain ")
xlabel("Frequency (Hz)");
ylabel("|SSB(f)|");
legend('filter','Hilbert')


                          %demodulation

ssb_dem1=ssb_hilbert.*(2*cos(wc*t));
ssb_dem2=ssb_filter.*(2*cos(wc*t));
SSB_dem1=centerfft(ssb_dem1,dt,N );
SSB_dem2=centerfft(ssb_dem2,dt,N );
SSB_dem1_lp=SSB_dem1.*lpf;
SSB_dem2_lp=SSB_dem2.*lpf;

%comparision
%time
figure('Name',"ssb dem filter(t)");
plot(t,m,'b','LineWidth',1.7) ;
hold on
plot(t,ssb_dem1,'LineWidth',1.2,'Color', '#D95319') ;  
xlabel('Time (s)');
ylabel('Amplitude');
title('SSB phase Demodulation');
legend('Original message','Recovered message');

figure('Name',"ssb dem phase(t)");
plot(t,m,'b','LineWidth',1.7) ;
hold on
plot(t,ssb_dem2,'LineWidth',1.2,'Color', '#D95319') ;  
xlabel('Time (s)');
ylabel('Amplitude');
title('SSB filter Demodulation');
legend('Original message','Recovered message');

%frequency
figure('Name',"SSB dem1 (f)");
plot(fs,abs(SSB_dem1_lp),'Color', '#D95319') ; 
hold on
plot(fs,abs(M_num),'b',LineWidth=1.2) ; 
xlim([-250 250]);
title("the  demodulation SSB filter method signal ")
xlabel("Frequency (Hz)");
ylabel("|SSB(f)|");
legend('filter','orginal')

figure('Name',"SSB dem2 (f)");
plot(fs,abs(SSB_dem2_lp),'Color', '#D95319') ; 
hold on
plot(fs,abs(M_num),'b',LineWidth=1.2) ; 
xlim([-250 250]);
title("the  demodulation SSB phase method signal ")
xlabel("Frequency (Hz)");
ylabel("|SSB(f)|");
legend('phase','orginal')



%***************************Conventional AM ********************

%**************************modulation********************
ka=[ 0.4 , 1.5];
S_AM=zeros(2,N);
s_am=zeros(2,length(m));

for i=1:2
s_am(i,:)=(1+ka(i).*m).*cos(wc*t);
S_AM(i,:)=centerfft(s_am(i,:),dt,N);
BW_am(i)=BW(fs,S_AM(i,:),'bp');
end

%****ka=0.4

%time domain
figure('Name',"ka=0.4 AM Modulation(t)"); 
plot(t,s_am(1,:),'b');
xlim([0,1]);
title(" the s_{AM} signal  for ka=0.4");
xlabel("time (sec)");
ylabel('Amplitude')


%frequency domain
figure('Name'," ka=0.4 AM Modulation(f)");
plot(fs,abs(S_AM(1,:))) ; 
xlim([-250 250]);
title("the S_{AM} signal for ka=0.4")
xlabel("Frequency (Hz)");
ylabel("|S_{AM}(f)|");

%****ka=1.2
%time domain
figure('Name',"ka=1.5 AM Modulation(t)"); 
plot(t,s_am(2,:),'b');
title(" the s_{AM} signal for ka=1.5");
xlabel("time (sec)");
ylabel('Amplitude')


%frequency domain
figure('Name',"k=1.5 AM Modulation(f)");
plot(fs,abs(S_AM(2,:))) ; 
xlim([-250 250]);
title("the S_{AM} signalfor ka=1.5")
xlabel("Frequency (Hz)");
ylabel("|S_{AM}(f)|");

%************************RC Envelope Detector********************


% 1/(2pi*fc)<<tau<<1/(2pi*fm) -> 0.000795<<tau<<0.00795

tau = [0.001,0.002,0.003,0.004,0.005,0.006,0.007];
ka = [0.4, 1.5];

AM_output = zeros(length(ka),length(tau),length(m));
AM_recovered = zeros(length(ka),length(tau),length(m));

for a = 1:length(ka)

    for rt = 1:length(tau)

        alpha = exp(-dt/tau(rt));
        y = zeros(1,length(m));

        for n = 2:length(m)

            if s_am(a,n) > y(n-1)
                % Capacitor charging
                y(n) = s_am(a,n);
            else
                % Capacitor discharging
                y(n) = alpha*y(n-1);
            end

        end

        AM_output(a,rt,:) = y;

        % Recover the message
        AM_recovered(a,rt,:) = (y-1)/ka(a);

    end
end

figure('Name','demodulation ka=0.4');

for rt = 1:length(tau)

    subplot(4,2,rt)

    plot(t,m,'b','LineWidth',1.2);
    hold on;
    plot(t,squeeze(AM_recovered(1,rt,:)),'r','LineWidth',1.2);
 xlim([0,.2]);
    title(['ka = 0.4, tau = ',num2str(tau(rt))]);
    xlabel('Time (s)');
    ylabel('Amplitude');
    legend('Original','Recovered');
    grid on;

end
figure('Name','demodulation ka=1.2');

for rt = 1:length(tau)

    subplot(4,2,rt)

    plot(t,m,'b','LineWidth',1.2);
    hold on;
    plot(t,squeeze(AM_recovered(2,rt,:)),'r','LineWidth',1.2);
    xlim([0,.2]);
    title(['ka = 1.5, tau = ',num2str(tau(rt))]);
    xlabel('Time (s)');
    ylabel('Amplitude');
    legend('Original','Recovered');
    grid on;

end


disp("The Bandwidth of m signal="+BW_m  )
disp("The Bandwidth of DSB signal="+BW_dsb )
disp("The Bandwidth of SSB filter signal="+BW_filter)
disp("The Bandwidth of SSB hilbert signal="+BW_hilb )
disp("The Bandwidth of AM signal for ka=0.4 ="+BW_am(1))
disp("The Bandwidth of AM signal for ka=1.5 ="+BW_am(2))