function freq = quake_frequency(target_t)
   % get seismic frequency using fft
   data = readtable('imperial_valley_1979_el_centro_6_waveform.csv');
   a = data.Acceleration_H230_g;
   t = data.Time_s;
   Fs = 50;
   window = 2;
   t_start = mod(max(t(1),target_t - window/2), t(end)-window);
   t_end = min(t(1), t_start + window);
   idx = (t >= t_start) & (t <= t_end);
   a_window = a(idx);
   N = length(a_window);
   Y = abs(fft(a_window-mean(a_window)));
   Y = Y(1:floor(N/2)+1);
   f = (0:floor(N/2))*Fs/N;
   Y(1)=0;
   [val,idx] = max(Y);
   freq = f(idx);
end

