import numpy as np
import matplotlib.pyplot as plt

# Wczytanie danych z pliku wygenerowanego przez C++
# Format kolumn: 
# 0: Re(Norm), 1: Im(Norm)
# 2: Re(X),    3: Im(X)
# 4: Re(T),    5: Im(T)
# 6: Re(V),    7: Im(V)
data = np.loadtxt('result2.dat')

# Ekstrakcja części rzeczywistych poszczególnych obserwabli
x_avg = data[:, 2]
t_avg = data[:, 4]
v_avg = data[:, 6]

# Utworzenie osi czasu (krok dt = 256.0)
dt = 1.0
time = np.arange(len(x_avg)) * dt

# Inicjalizacja płótna z dwoma osobnymi wykresami (jeden pod drugim)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))

# 1. Wykres obu energii na jednym plocie
ax1.plot(time, t_avg, label=r'Energia kinetyczna $\langle T \rangle$', color='blue', linewidth=2)
ax1.plot(time, v_avg, label=r'Energia potencjalna $\langle V \rangle$', color='red', linewidth=2)
ax1.set_title('Zależność średniej energii kinetycznej i potencjalnej od czasu')
ax1.set_xlabel('Czas [okresy T]')
ax1.set_ylabel('Energia [Hartree]')
ax1.legend()
ax1.grid(True, linestyle='--', alpha=0.7)

# 2. Wykres średniego położenia
ax2.plot(time, x_avg, label=r'Średnie położenie $\langle x \rangle$', color='green', linewidth=2)
ax2.set_title('Zależność średniego położenia od czasu')
ax2.set_xlabel('Czas [okresy T]')
ax2.set_ylabel('Położenie [Bohr]')
ax2.legend()
ax2.grid(True, linestyle='--', alpha=0.7)

# Poprawa odstępów i wyświetlenie wykresów
plt.tight_layout()
# plt.show()
plt.savefig('zad4b.png')
