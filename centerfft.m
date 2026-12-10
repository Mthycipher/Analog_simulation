function [M_norm]= centerfft(m,L)
M= fftshift(fft(m)); 
M_norm=abs(M/L) ;%mag of m signal
end