import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_potential():
    # Wczytanie danych z pliku v.dat
    # Zakładamy brak nagłówka (x, y, V rozdzielone przecinkiem)
    try:
        df = pd.read_csv('v.dat', header=None, names=['x', 'y', 'V'])
    except FileNotFoundError:
        print("Nie znaleziono pliku v.dat!")
        return

    # Usunięcie powielonych punktów (częste zjawisko na stykach elementów w MES)
    df = df.sort_values(by='V', ascending=False)
    # df = df.drop_duplicates(subset=['x', 'y'])

    x = df['x'].values
    y = df['y'].values
    V = df['V'].values

    # Ustawienia rozmiaru wykresu
    plt.figure(figsize=(10, 6))

    # Generowanie wypełnionego wykresu konturowego
    # levels=50 określa gładkość przejść kolorów
    contour = plt.scatter(x, y, c=V, cmap='inferno', marker='s', s=15)

    # Dodanie paska kolorów z prawej strony
    cbar = plt.colorbar(contour)
    cbar.set_label('Potencjał V (j.u.)')

    # Formatowanie osi i tytułu
    plt.title('Elektrostatyczny potencjał uwięzienia w drucie kwantowym')
    plt.xlabel('x (nm)')
    plt.ylabel('y (nm)')

    # Bardzo ważne: wymuszenie równych proporcji osi X i Y, 
    # aby struktura w kształcie litery 'T' zachowała prawidłową geometrię
    plt.gca().set_aspect('equal', adjustable='box')

    # Zapis do pliku i wyświetlenie
    plt.savefig('potencjal_2D.png', dpi=600)
    print("Wykres zapisano jako potencjal_2D.png")
    
    # plt.show()

    tolerancja = 1e-5
    maska_y0 = np.abs(df['y'] - 0.0) < tolerancja
    przekroj_y0 = df[maska_y0].sort_values(by='x')

    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_y0['x'], przekroj_y0['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla y = 0 nm')
    plt.xlabel('x (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_y0.png', dpi=600)

    maska_y_a = np.abs(df['y'] + 37.5) < tolerancja
    przekroj_y_a = df[maska_y_a].sort_values(by='x')
    
    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_y_a['x'], przekroj_y_a['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla y = - 37.5 nm')
    plt.xlabel('x (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_y_a.png', dpi=600)

    maska_y_2a = np.abs(df['y'] + 25.0) < tolerancja
    przekroj_y_2a = df[maska_y_2a].sort_values(by='x')
    
    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_y_2a['x'], przekroj_y_2a['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla y = -25 nm')
    plt.xlabel('x (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_y_2a.png', dpi=600)

    maska_x0 = np.abs(df['x'] - 0.0) < tolerancja
    przekroj_x0 = df[maska_x0].sort_values(by='y')
    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_x0['y'], przekroj_x0['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla x = 0 nm')
    plt.xlabel('y (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_x0.png', dpi=600)

    maska_x9 = np.abs(df['x'] - 9.0) < 0.5
    przekroj_x9 = df[maska_x9].sort_values(by='y')
    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_x9['y'], przekroj_x9['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla x = 9 nm')
    plt.xlabel('y (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_x9.png', dpi=600)

    maska_x50 = np.abs(df['x'] - 50.0) < 1.
    przekroj_x50 = df[maska_x50].sort_values(by='y')
    print(przekroj_x50)
    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_x50['y'], przekroj_x50['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla x = 50 nm')
    plt.xlabel('y (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_x50.png', dpi=600)
    # plt.show()

    maska_x90 = np.abs(df['x'] - 90.0) < 0.5
    przekroj_x90 = df[maska_x90].sort_values(by='y')
    plt.figure(figsize=(8, 4))
    plt.plot(przekroj_x90['y'], przekroj_x90['V'], '-k', linewidth=2)
    plt.title('Przekrój potencjału dla x = 90 nm')
    plt.xlabel('y (nm)')
    plt.ylabel('Potencjał V')
    plt.grid(True)
    plt.savefig('przekroj_x90.png', dpi=600)

if __name__ == '__main__':
    plot_potential()