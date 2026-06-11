# Implementación de simulación de un modelo de RayTracing

Implementado en C++, la compilación de los códigos se realiza mediante WSL

## Estructura del proyecto
```text
├── README.md
├── src
│   └── prueba_receptor.cpp
└── view
    └── prueba_grafica.cpp
```

## Para la prueba_grafica es necesario instalar la biblioteca raylib

``` bash
# 1. Clonar el código fuente
git clone https://github.com/raysan5/raylib.git raylib
cd raylib/src

# 2. Compilar Raylib
make PLATFORM=PLATFORM_DESKTOP

# 3. Instalarlo en tu sistema (para que C++ lo encuentre automáticamente)
sudo make install
```

Para compilarlo se debe ejecutar lo siguiente

```bash
g++ main.cpp -o simulador -lraylib -lGL -lm -lpthread -ldl -lrt -lX11
```

Y se ejecuta como se muestra acontinuación
```bash
./simulador
```