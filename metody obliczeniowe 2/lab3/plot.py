import matplotlib.pyplot as plt
import csv
import os

# Lista liczby elementów użytych w programie C++
N_list = [5, 10, 20]

for N in N_list:
    nodes_file = f"wezly_N{N}.csv"
    dense_file = f"geste_N{N}.csv"

    # Sprawdzanie, czy pliki z danymi istnieją
    if not os.path.exists(dense_file):
        print(f"Brak pliku {dense_file}, upewnij się, że program C++ wygenerował dane dla N={N}.")
        continue

    # Inicjalizacja list do przechowywania danych z gęstej siatki
    x_dense = []
    u_mes_dense = []
    u_dokladne = []
    u_bis = []
    minus_rho = []

    # Odczyt danych z pliku geste_N{N}.csv (bez użycia pandas)
    with open(dense_file, 'r') as f:
        reader = csv.reader(f)
        next(reader)  # Pominięcie nagłówka
        for row in reader:
            x_dense.append(float(row[0]))
            u_mes_dense.append(float(row[1]))
            u_dokladne.append(float(row[2]))
            u_bis.append(float(row[3]))
            minus_rho.append(float(row[4]))

    # Odczyt danych z pliku wezly_N{N}.csv
    x_nodes = []
    u_mes_nodes = []
    if os.path.exists(nodes_file):
        with open(nodes_file, 'r') as f:
            reader = csv.reader(f)
            next(reader)  # Pominięcie nagłówka
            for row in reader:
                x_nodes.append(float(row[0]))
                u_mes_nodes.append(float(row[1]))

    # Obliczenie błędu (rozw. dokładne - MES) zgodnie z poleceniem 5. z PDF
    error = [dokl - mes for dokl, mes in zip(u_dokladne, u_mes_dense)]

    # Konfiguracja okna z wykresami (3 wykresy jeden pod drugim)
    fig, axs = plt.subplots(3, 1, figsize=(10, 15))
    fig.suptitle(f"Analiza MES dla N={N} elementów kwadratowych", fontsize=16)

    # WYKRES 1: Punkt 4.5 - Rozwiązanie dokładne vs MES (z węzłami)
    axs[0].plot(x_dense, u_dokladne, label='u dokładne', color='black', linewidth=2)
    axs[0].plot(x_dense, u_mes_dense, label='u MES (wewnątrz el.)', color='blue', linestyle='--')
    if x_nodes:
        axs[0].plot(x_nodes, u_mes_nodes, 'ro', label='Węzły MES', markersize=6)
    axs[0].set_title("Porównanie rozwiązań: Dokładne vs MES")
    axs[0].set_xlabel("x")
    axs[0].set_ylabel("u(x)")
    axs[0].legend()
    axs[0].grid(True)

    # WYKRES 2: Punkt 5 - Różnica między rozwiązaniem dokładnym a MES
    axs[1].plot(x_dense, error, label='Błąd (u_dokładne - u_MES)', color='red')
    axs[1].set_title("Wykres błędu")
    axs[1].set_xlabel("x")
    axs[1].set_ylabel("Błąd")
    axs[1].legend()
    axs[1].grid(True)

    # WYKRES 3: Punkt 5 - Druga pochodna u''(x) oraz -rho(x)
    axs[2].plot(x_dense, minus_rho, label=r'$-\rho(x)$', color='black', linewidth=2)
    axs[2].plot(x_dense, u_bis, label=r"$u''(x)$ MES", color='green', linestyle='--')
    axs[2].set_title(r"Porównanie drugiej pochodnej $u''(x)$ i gęstości $-\rho(x)$")
    axs[2].set_xlabel("x")
    axs[2].legend()
    axs[2].grid(True)

    # Poprawienie marginesów i wyświetlenie wykresu
    plt.tight_layout()
    plt.subplots_adjust(top=0.95)
    
    # Odkomentuj poniższą linię, jeśli chcesz automatycznie zapisywać wykresy do plików PNG
    plt.savefig(f"wykresy_N{N}.png", dpi=300)
    
    plt.show()