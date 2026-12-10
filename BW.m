function [B]= BW(fs,M_norm)
therehold=0.01*max(M_norm);
index=find(fs>=0 & M_norm>=therehold);
f_low  = min(fs(index));
f_high = max(fs(index));

        B = f_high - f_low;  
end