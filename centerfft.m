function [M_norm]= centerfft(m,dt,Nfft)
M= fftshift(fft(m,Nfft)); 
M_norm= M*dt ;%mag of m signal
end