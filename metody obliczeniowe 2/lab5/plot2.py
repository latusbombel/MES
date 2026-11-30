import numpy as np
import matplotlib.pyplot as plt

# Zdefiniowane liczby elementów (zgodnie ze strukturą plików generowanych przez program C++)
N_tabs = [6, 24, 48]
dt = 256.0 # Krok czasowy w jednostkach atomowych

# Inicjalizacja wykresów
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))

# Definicja kolorów dla poszczególnych siatek obliczeniowych, by ułatwić rozróżnienie
colors = {6: 'blue', 24: 'green', 48: 'red'}
line_styles = {'T': '-', 'V': '--', 'X': '-'}

for N in N_tabs:
    filename = f'result{N}.dat'
    try:
        # Wczytanie danych (Format: Re(Norm) Im(Norm) Re(X) Im(X) Re(T) Im(T) Re(V) Im(V))
        data = np.loadtxt(filename)
        
        # Ekstrakcja poszczególnych kolumn obserwabli (części rzeczywiste)
        x_avg = data[:, 2]
        t_avg = data[:, 4]
        v_avg = data[:, 6]
        
        # Oś czasu
        time = np.arange(len(x_avg)) * dt
        
        # Oś Y górnego wykresu - Energia Kinetyczna (linia ciągła) i Potencjalna (linia przerywana)
        ax1.plot(time, t_avg, linestyle=line_styles['T'], color=colors[N], 
                 label=r'$\langle T \rangle$, N=' + str(N))
        ax1.plot(time, v_avg, linestyle=line_styles['V'], color=colors[N], 
                 label=r'$\langle V \rangle$, N=' + str(N))
        
        # Oś Y dolnego wykresu - Średnie Położenie
        ax2.plot(time, x_avg, linestyle=line_styles['X'], color=colors[N], 
                 label=r'$\langle x \rangle$, N=' + str(N))
                 
    except FileNotFoundError:
        print(f"Brak pliku {filename}. Pomięto N={N}.")

# Stylizacja i opisy pierwszego wykresu (Energie)
ax1.set_title('Wpływ gęstości siatki elementów (N) na średnią energię')
ax1.set_xlabel('Czas [j.a.]')
ax1.set_ylabel('Energia [Hartree]')
ax1.legend(loc='upper right', bbox_to_anchor=(1.15, 1))
ax1.grid(True, linestyle='--', alpha=0.7)

# Stylizacja i opisy drugiego wykresu (Położenie)
ax2.set_title('Wpływ gęstości siatki elementów (N) na średnie położenie')
ax2.set_xlabel('Czas [j.a.]')
ax2.set_ylabel('Położenie [Bohr]')
ax2.legend(loc='upper right', bbox_to_anchor=(1.15, 1))
ax2.grid(True, linestyle='--', alpha=0.7)

# Wyrównanie układu z uwzględnieniem wysuniętej legendy
plt.tight_layout()
plt.subplots_adjust(right=0.85)
# plt.show()
plt.savefig("zad4a.png")