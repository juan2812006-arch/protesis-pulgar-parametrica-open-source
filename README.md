# Prótesis de pulgar paramétrica open source

Prótesis mecánica de pulgar, de código abierto, que se ajusta a la medida de cada paciente. Se toman 11 medidas de la mano con un calibrador, se escriben en el modelo y FreeCAD calcula las 5 piezas listas para imprimir en 3D.

![Prótesis ensamblada en extensión y en flexión de 15° y 30°, la punta se dobla hacia la palma](docs/img/ensamblaje.png)

## Qué hace

- **A medida.** Cubre pulgares desde niños de unos 6 años hasta adultos grandes (de 0,70 a 1,20 veces la talla de referencia) y admite proporciones distintas, como muñón corto o largo, muñón cónico o nudillo ancho.
- **Funcional.** Es un mecanismo de cuatro barras. Al doblar el muñón, la punta de la prótesis se flexiona.
- **Imprimible.** Son 5 piezas (Ring, Cup, Link, Tip y TipInsert) y 7 tornillos estándar, iguales en todas las tallas.
- **Huella de la yema seleccionable.** Puede ser huella dactilar, estrella, corazón o araña. Se adapta a la talla sin bajar de los mínimos que se pueden imprimir.
- **Comprobaciones automáticas.** El modelo genera un informe que avisa si las medidas quedan fuera del rango validado.

El modelo actual es para la **mano izquierda** y funciona con **FreeCAD 1.1** en Windows, Mac y Linux.

## Descarga y uso

1. Descarga `Protesis_Pulgar_v09.zip` desde la sección [Releases](../../releases) del repositorio. Trae el modelo, el instalador y las guías.
2. Sigue el `LEEME.pdf` que viene dentro. El proceso es instalar una vez, medir, generar, exportar a STL e imprimir.

Las guías también están en este repositorio.

- [`guias/LEEME.pdf`](guias/LEEME.pdf), resumen en 5 pasos
- [`guias/Guia_de_uso.pdf`](guias/Guia_de_uso.pdf), instalación, uso, impresión, montaje y tornillos
- [`guias/Guia_medidas_pulgar.pdf`](guias/Guia_medidas_pulgar.pdf), cómo tomar las 11 medidas, con hoja de registro

## Contenido del repositorio

| Carpeta | Contenido |
|---|---|
| `instalacion/` | Instalador (`Instalar_Protesis.FCMacro`), macros `Medidas_Protesis` y `Exportar_STL`, y el módulo `ProtesisParam` que deforma las piezas según las medidas |
| `guias/` | Guías en PDF |
| `docs/img/` | Imágenes del README |

El modelo de FreeCAD (`Protesis_parametrica_v09.FCStd`, 87 MB) se publica como archivo descargable del Release para no cargar el historial de git.

## Cómo funciona por dentro

Cada pieza parte de una forma nominal aprobada (talla 1). El nodo `WarpBase` del módulo `ProtesisParam` la deforma por zonas. Las zonas anatómicas siguen las medidas del dedo, las articulaciones se mantienen rígidas y las uniones intermedias se estiran. Así los ejes, los tornillos y las holguras no cambian entre tallas y la forma exterior sí. Las medidas viven en hojas de cálculo del documento (`Anatomia`, `Derivados`, `Informe`).

Para colaborar, el punto de entrada es `instalacion/ProtesisParam/pp_warp.py`, donde están los campos de deformación de cada pieza.

## Aviso importante

Este proyecto **no es un dispositivo médico certificado**. Se publica con fines educativos y humanitarios y sin ninguna garantía. Cualquier prótesis fabricada con él debe ajustarse y revisarse con la supervisión de un profesional de la salud. Quien la fabrique y la use lo hace bajo su propia responsabilidad.

## Licencia

- **Diseño, modelo 3D, guías e imágenes** bajo [CC BY-NC-SA 4.0](LICENSES/CC-BY-NC-SA-4.0.txt). Se puede usar, modificar y compartir libremente dando crédito, sin fines comerciales y compartiendo las versiones derivadas con la misma licencia.
- **Código** (macros y módulo `ProtesisParam`) bajo [MIT](LICENSES/MIT.txt).

Detalles en [`LICENSE.md`](LICENSE.md).

## Autores

- **Juan Andres Martinez Castellanos**, diseño, reconstrucción CAD y parametrización
- **Ana Rebeca Torres Vargas**, colaboradora
