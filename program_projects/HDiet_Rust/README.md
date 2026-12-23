# HDiet 1.4 em Rust

Este projeto é a versão em Rust da calculadora HDiet 1.4, com egui e eframe. O original em Python está em `../HDiet_vPython/hdiet_gui.py`. A interface e os relatórios continuam em inglês. O guia rápido está em LEIA-ME.txt.

## Compilar no Windows x64

1. Instale o Rust pelo [rustup](https://rust-lang.org/tools/install/) e os pré-requisitos de C++ e Windows SDK indicados pelo instalador.
2. Descompacte o projeto e abra a pasta que contém Cargo.toml no RustRover ou em um terminal.
3. Execute compilar_windows.bat ou use os comandos abaixo. A primeira compilação baixa as dependências.

```powershell
cargo test --locked
cargo build --locked --release
.\target\release\HDiet.exe
```

O RustRover é opcional. O comando `cargo run --locked` executa uma compilação de desenvolvimento. O programa requer suporte gráfico a OpenGL. O executável publicado, `HDiet_vRust.exe`, foi compilado por compilar_HDiet.bat com Rust 1.100.1 para x86_64-pc-windows-msvc e depende do Microsoft Visual C++ runtime (VCRUNTIME140.dll). Outra versão do compilador pode gerar um arquivo com hash diferente.

## Organização

| Arquivo | Conteúdo |
|---|---|
| src/lib.rs | Modelo em f64, validação, cesta e leitura do JSON |
| src/data.rs | Matriz de oito radionuclídeos por seis idades, nomes e ajuda contextual |
| src/main.rs | Interface, edição, diálogos nativos e teste de interação |
| src/output.rs | Formatação, relatório TXT e exportação CSV |
| src/guide.txt | Ajuda metodológica, adaptada da versão em Python |
| tests/parity.rs | Testes de equivalência, parâmetros, validação e exportação |
| tests/reference.json | Resultados numéricos de referência obtidos diretamente do Python |
| tests/reference.py | Gerador opcional dos dados de teste |

## Conferência com o original

O teste python_14 verifica 120 pares de alimentos em seis idades, totalizando 240 cálculos individuais e 120 cestas. Usa tolerância relativa de 1e-12 e compara faixas e a escolha do termo da série do tório por igualdade. Os dados incluem a farinha de castanha-do-brasil, entradas parciais, zeros medidos, cenários personalizados e alterações de parâmetros. Os testes verificam a reprodução do código, sem uma avaliação científica independente das hipóteses.

Para testar o núcleo sem interface, rode `cargo test --release --locked --no-default-features`. O Python só é necessário para gerar novamente a referência. Nesse caso, com o script original e tkinter disponíveis, execute a partir da pasta do projeto o comando abaixo. Ele atualiza tests/reference.json.

```powershell
python tests/reference.py "C:\caminho\hdiet_gui.py"
```

SHA-256 do Python usado na comparação

```
811275db15bdd4c1edd6544fc8a0a77f117643e306671b16a6d28da186870bde
```

## Diferenças de uso

- A seleção de idade fica no cabeçalho. Depois do primeiro cálculo, a edição dos campos recalcula a amostra. A cesta usa uma cópia das medições no momento da inclusão.
- As alterações da aba Parameters ficam em rascunho até Apply changes. Os limites nessa aba antecipam os novos valores. Um coeficiente que difere do original é preservado mesmo se a diferença for pequena.
- O formato do TXT e a quantidade de casas exibidas mudaram. O CSV conserva mais dígitos, delimita os campos por vírgula e protege nomes que poderiam ser tratados como fórmulas. Os valores numéricos aceitam ponto ou vírgula decimal, sem separador de milhares.
- A validação rejeita valores não finitos, fatores negativos e configurações inválidas. Os arquivos JSON das versões anteriores podem omitir parâmetros novos, preenchidos com os padrões da versão 1.4.
- A comparação tradicional preserva o detalhe do Python que usa Th-232 se Ra-228 for zero e Th-232 foi medido. K-40 permanece fora de H_diet.
- O teste da interface simula cliques no egui. O executável publicado não tem assinatura digital.
