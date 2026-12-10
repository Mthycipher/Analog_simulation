

%time domain
figure('Name',"m(t)"); 
plot(t,m,'b');
xlim([0 2]);
title(" the m signal ");
xlabel("time (sec)");


%frequency domain
figure('Name',"M(f)");
stem(fs,M) ; 
xlim([-60 60]);
title("the M signal")
xlabel("Frequency (Hz)");
ylabel("|M(f)|");
