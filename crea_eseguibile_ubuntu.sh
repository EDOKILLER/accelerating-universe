#!/bin/bash
# L'universo che accelera 1.1 – autotest, compilazione con PyInstaller e installazione su Ubuntu
# © 2026 Edoardo Battistel · licenza BSD-3
# Uso: bash crea_eseguibile_ubuntu.sh   (dalla cartella versione_1.1; chiudere prima il programma)
set -e
cd "$(dirname "$0")"
PY="$HOME/Claude/Astropy/venv_compila/bin/python"
NOME="EnergiaOscura"
CLASSE="Energiaoscura"        # classe vera della finestra Tk (solo l'iniziale maiuscola)

echo "=== L'universo che accelera 1.1 – $(date '+%d/%m/%Y %H:%M') ==="
if pgrep -f "$HOME/.local/bin/$NOME" >/dev/null 2>&1; then
    echo "Il programma è aperto: chiudilo prima (altrimenti «File di testo occupato»)."; exit 1
fi
for f in energia_oscura.py motore_eo.py finestra_comune.py universo.html energia_oscura.png; do
    [ -f "$f" ] || { echo "Manca $f"; exit 1; }
done
grep -q 'VERSIONE_FINESTRA = "1.1"' finestra_comune.py || echo "ATTENZIONE: finestra_comune.py non è la 1.1"

echo "--- 1. Autotest dello script (Python di sistema)"
python3 energia_oscura.py --autotest 2>&1 | tee autotest_script.txt
grep -q "AUTOTEST SUPERATO" autotest_script.txt || { echo "Autotest dello script NON superato: mi fermo."; exit 1; }

echo "--- 2. Compilazione"
rm -rf build dist "$NOME.spec"
"$PY" -m PyInstaller --noconfirm --onefile --name "$NOME" \
    --add-data "universo.html:." --add-data "energia_oscura.png:." \
    --hidden-import PIL._tkinter_finder \
    --exclude-module astropy --exclude-module scipy \
    energia_oscura.py 2>&1 | tail -5

echo "--- 3. Autotest dell'eseguibile"
./dist/$NOME --autotest 2>&1 | tee autotest_eseguibile.txt
grep -q "AUTOTEST SUPERATO" autotest_eseguibile.txt || { echo "Autotest dell'eseguibile NON superato: non installo."; exit 1; }

echo "--- 4. Installazione"
mkdir -p "$HOME/.local/bin" "$HOME/.local/share/icons" "$HOME/.local/share/applications"
cp "dist/$NOME" "$HOME/.local/bin/$NOME"
cp energia_oscura.png "$HOME/.local/share/icons/energia_oscura.png"
DESK="$HOME/.local/share/applications/energiaoscura.desktop"
cat > "$DESK" <<FINE
[Desktop Entry]
Type=Application
Name=L'universo che accelera
Comment=Supernove di Pantheon+ ed energia oscura: il viaggio 3D, l'universo che si gonfia, i calcoli – © 2026 Edoardo Battistel
Exec=$HOME/.local/bin/$NOME
Icon=$HOME/.local/share/icons/energia_oscura.png
Terminal=false
Categories=Education;Science;Astronomy;
StartupWMClass=$CLASSE
Actions=viaggio;gonfia;salvaschermo;

[Desktop Action viaggio]
Name=Il viaggio tra le supernove
Exec=$HOME/.local/bin/$NOME --viaggio

[Desktop Action gonfia]
Name=L'universo che si gonfia
Exec=$HOME/.local/bin/$NOME --gonfia

[Desktop Action salvaschermo]
Name=A tutto schermo
Exec=$HOME/.local/bin/$NOME --salvaschermo
FINE
chmod +x "$DESK"
SCRIVANIA="$(xdg-user-dir DESKTOP 2>/dev/null || echo "$HOME/Scrivania")"
cp "$DESK" "$SCRIVANIA/" && chmod +x "$SCRIVANIA/energiaoscura.desktop"
gio set "$SCRIVANIA/energiaoscura.desktop" metadata::trusted true 2>/dev/null || true
update-desktop-database "$HOME/.local/share/applications" 2>/dev/null || true
echo "Installato: $HOME/.local/bin/$NOME (menu e Scrivania, StartupWMClass=$CLASSE)"
ls -la "$HOME/.local/bin/$NOME"
echo "=== FINE ==="
