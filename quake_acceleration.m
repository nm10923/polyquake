function A = quake_acceleration(R)
   data = readtable('imperial_valley_1979.csv');
   head(data);
   r = data.FaultTraceDistance_km;
   A = data.PGA_HorizontalMax_g;
   % remove any bits that aren't NaN
   valid = ~isnan(A);
   r = r(valid);
   A = A(valid);
   % A(r) = (C/r^n)-e^-kr
   p = polyfit(log(r), log(A), 1);
   n = -p(1);
   C = exp(p(2));
   A = C .* R.^(-n);
end
