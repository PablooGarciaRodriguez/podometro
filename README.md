# Podómetro web

**Tratamiento Digital de Señal Aplicado · Trabajo del 2.º parcial · Tema C1**
Pablo García Rodríguez · Grado en Ingeniería en Tecnologías de Telecomunicación · Curso 2026/2027

Aplicación web que cuenta los pasos, estima la cadencia, distingue entre andar y correr y estima la distancia recorrida a partir del acelerómetro del móvil. Funciona en el navegador, sin instalar nada.

**Aplicación:** https://pabloogarciarodriguez.github.io/podometro/

---

## Cómo usar la aplicación

1. Abre el enlace en el navegador del móvil (probado en iPhone con Safari).
2. Escribe tu altura en centímetros (se usa para estimar la distancia).
3. Pulsa **Empezar**. En iOS, acepta el permiso de acceso a los sensores de movimiento.
4. Anda o corre con el móvil en la mano o en el bolsillo. La pantalla muestra:
   - **Pasos**: con confirmación por regularidad (y, en pequeño, los que contaría el detector sin ella).
   - **Cadencia**: de los últimos 5 s y media de la sesión, en pasos/min.
   - **Actividad**: Quieto, Andando o Corriendo.
   - **Distancia** estimada.
   - **Gráfica** de los últimos 10 s: señal filtrada, umbral (línea discontinua) y picos (rojo = paso aceptado, gris = descartado o pendiente).
5. **Parar/Continuar** detiene o reanuda la sesión, y **Reiniciar** pone todo a cero.
6. **Exportar CSV** guarda dos ficheros para validar en MATLAB:
   - `crudo_*.csv`: datos del sensor tal como llegan (`t` en s, `x`, `y`, `z` en m/s²).
   - `procesado_*.csv`: salida de la app (`n`, `t`, `y` = señal filtrada, `paso` = detector simple, `paso_v2` = paso confirmado).

> La página debe servirse por **HTTPS**, porque el navegador solo da acceso a los sensores en páginas seguras. GitHub Pages ya lo hace. Si se abre `index.html` como archivo local, los sensores no funcionan.

---

## Cadena de procesado

```
Acelerómetro (DeviceMotion, ~60 Hz, muestreo NO uniforme)
  → Remuestreo a rejilla uniforme fs = 50 Hz (interpolación lineal)
  → Módulo |a| = √(x² + y² + z²)                       (no depende de la orientación)
  → Filtro FIR paso banda 0,5–3 Hz                       (Hamming, orden 150, retardo 1,5 s)
  → Detección de picos                                   (umbral = máx(1,5 ; 0,6·RMS de 2 s), refractario 0,3 s)
  → Confirmación por regularidad de la zancada           (5 picos seguidos, ±15 %, pausa máx. 1,5 s)
  → Cadencia por autocorrelación                         (ventana de 5 s, 1 vez/s, retardos 0,25–0,75 s)
  → Ampliaciones: andar/correr (≥140 pasos/min) y distancia (0,415·h andando, 0,60·h corriendo)
```

Todo el procesado está **programado a mano en `podometro.js`**, sin librerías de señal, y se ha validado muestra a muestra frente a MATLAB (error máximo ~10⁻¹³ m/s², los mismos pasos en la misma muestra).

---

## Estructura del repositorio

| Ruta | Contenido |
|---|---|
| `index.html` | Interfaz: tarjetas, gráfica, botones, permiso del sensor, Wake Lock y exportación de CSV |
| `podometro.js` | Procesado de la señal (ver tabla siguiente) |
| `matlab/` | Prototipo, medidas y validación en MATLAB |
| `datos/MobileSensorData/` | Grabaciones de MATLAB Mobile a 100 Hz (`.mat` y `.csv`), con los pasos contados a mano |
| `datos/app/` | Pruebas exportadas por la app (`crudo_*.csv` y `procesado_*.csv`) |
| `resultados/` | Tablas generadas por los scripts y figura de validación |

### `podometro.js`

| Función / método | Qué hace |
|---|---|
| `CONFIG` | Todos los parámetros de la cadena (fs, orden y banda del FIR, umbral, tolerancias…) |
| `disenarFIR(N, f1, f2, fs)` | Diseña el FIR paso banda por el método de las ventanas (Hamming), normalizado a ganancia 1 en el centro de la banda, como `fir1` |
| `Podometro.push(t, x, y, z)` | Recibe cada muestra del sensor, la remuestrea a 50 Hz y calcula el módulo |
| `_procesarUniforme()` | Convolución con buffer circular, RMS móvil, umbral adaptativo y detección de picos |
| `_regularidad(k)` | Confirmación de la marcha comparando zancadas |
| `_cadencia()` | Cadencia por autocorrelación de los últimos 5 s |
| `_actividad()` | Andar/correr con los últimos 4 intervalos y suma de la distancia |
| `marchaActiva()`, `actividad()`, `cadenciaMedia()` | Estado que muestra la interfaz |

### Scripts de MATLAB (`matlab/`)

| Script | Qué hace | Salida |
|---|---|---|
| `prototipo_podometro_corregido.m` | Cadena completa paso a paso con gráficas de cada bloque (muestreo, señal, espectro, filtros FIR/IIR, detección, cadencia por autocorrelación y FFT) | Figuras |
| `prototipo_bolsillo_corregido.m` | Igual, con la grabación del móvil en el bolsillo | Figuras |
| `medidas_todas.m` | Conteo FIR frente a IIR, efecto de fs (10/25/50 Hz) con y sin antialiasing, coste y retardo de los filtros | `tabla1`, `tabla2`, `tabla3` |
| `barrido_regularidad.m` | Barrido de configuraciones del detector (umbral mínimo, tolerancia, nº de picos) | `tabla4_barrido.csv` |
| `clasificar_actividad.m` | Ampliación andar/correr y distancia sobre las grabaciones | `tabla5_actividad.csv` |
| `validar_app.m` | Validación de la app: pasa el CSV crudo por MATLAB y lo compara muestra a muestra con el procesado del móvil | Figura y error |
| `exportar_csv.m` | Convierte las grabaciones `.mat` a CSV | `.csv` |
| `ver_grabaciones.m` | Dibuja todas las grabaciones | Figura |

Requisitos: MATLAB (probado en R2026b) con **Signal Processing Toolbox**.

---

## Cómo reproducir los resultados

1. Descarga el repositorio (*Code → Download ZIP*) y descomprímelo.
2. En MATLAB, pon como carpeta actual la carpeta **`matlab/`** del repositorio. Los scripts usan rutas relativas (`../datos`, `../resultados`).
3. Ejecuta el script que quieras:
   - `medidas_todas`, `barrido_regularidad` y `clasificar_actividad` regeneran las tablas de `resultados/`.
   - `validar_app` compara la app con MATLAB. Para validar otra prueba, cambia los nombres de `archivoCrudo` y `archivoProcesado` por los de otro par de ficheros de `datos/app/`.
4. Para hacer una prueba nueva: abre la app en el móvil, pulsa Empezar, anda contando los pasos, pulsa **Exportar CSV**, copia los dos ficheros a `datos/app/` y ejecuta `validar_app`.

### Grabaciones de MATLAB Mobile (100 Hz)

| Archivo | Situación | Pasos reales |
|---|---|---|
| `mano_100` | Andar, móvil en la mano | 100 |
| `100_bolsillo` | Andar, móvil en el bolsillo | 100 |
| `lento_30seg` | Andar lento | 48 |
| `rapido_30seg` | Andar rápido | 65 |
| `correr_57pasos_20seg` | Correr | 57 |
| `quieto_20seg` | Móvil quieto | 0 |
| `falsos_20seg` | Gestos con el móvil sin andar | 0 |

---

## Publicar la app en GitHub Pages

*Settings → Pages → Source: Deploy from a branch → Branch: `main` / `(root)` → Save.* En 1–2 minutos queda disponible en `https://<usuario>.github.io/podometro/`. Tras actualizar los archivos, Safari puede mostrar la versión anterior desde su caché; se evita añadiendo `?v=2` (u otro número) al final del enlace.

---

## Limitaciones

- Al andar lento puede contar algún paso doble y al correr puede perder alguno.
- El contador va 1,5 s por detrás por el retardo del filtro FIR.
- Con la pantalla bloqueada el navegador deja de enviar datos del sensor.
- La distancia es una estimación que no se ha validado con una distancia medida.
- Es un prototipo académico, no un dispositivo certificado.

## Uso de inteligencia artificial

El código se desarrolló con ayuda del asistente Claude (Anthropic), verificando cada parte con datos reales, con MATLAB y contando los pasos a mano. El detalle de cómo se usó, los errores detectados y cómo se corrigieron está en el apartado 6 de la memoria.
