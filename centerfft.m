function [M_norm]= centerfft(m,dt,Nfft)
M= fftshift(fft(m,Nfft)); 
M_norm= M*dt ;
end