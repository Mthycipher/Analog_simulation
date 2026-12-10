function [B]= BW(fs,M)
therehold=0.01*max(abs(M));
index=find(fs>=0 & M>=therehold);
f_low  = min(fs(index));
f_high = max(fs(index));
if (f_high==f_low)
        B = f_high;         
    else
        B = f_high - f_low;  
end
end