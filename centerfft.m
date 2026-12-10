function [M_norm]= centerfft(m,dt)
M= fftshift(fft(m)); 
M_norm= M*dt ;%mag of m signal
end