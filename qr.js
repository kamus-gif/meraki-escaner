/* Generador de códigos QR propio (sin librerías externas).
 * Modo byte, corrección de errores nivel M, versiones 1 a 10 (hasta 150 bytes).
 * Uso: const m = qrMatriz("texto");  // m[y][x] === true => módulo negro
 * Algoritmo estándar ISO/IEC 18004 (Reed-Solomon sobre GF(256), 8 máscaras con penalización). */
(function (global) {
  'use strict';
  var ECC_M = [-1, 10, 16, 26, 18, 24, 16, 18, 22, 22, 26];   // palabras de corrección por bloque
  var BLOQUES_M = [-1, 1, 1, 1, 2, 2, 4, 4, 4, 5, 5];          // cantidad de bloques

  function utf8(s) { return Array.prototype.slice.call(new TextEncoder().encode(s)); }
  function bit(x, i) { return ((x >>> i) & 1) !== 0; }

  function modulosDatos(ver) {
    var r = (16 * ver + 128) * ver + 64;
    if (ver >= 2) { var n = Math.floor(ver / 7) + 2; r -= (25 * n - 10) * n - 55; if (ver >= 7) r -= 36; }
    return r;
  }
  function posAlineacion(ver) {
    if (ver === 1) return [];
    var n = Math.floor(ver / 7) + 2;
    var paso = Math.ceil((ver * 4 + 4) / (n * 2 - 2)) * 2;
    var r = [6];
    for (var pos = ver * 4 + 10; r.length < n; pos -= paso) r.splice(1, 0, pos);
    return r;
  }
  function gfMul(x, y) {
    var z = 0;
    for (var i = 7; i >= 0; i--) { z = (z << 1) ^ ((z >>> 7) * 0x11D); z ^= ((y >>> i) & 1) * x; }
    return z;
  }
  function rsDivisor(grado) {
    var r = []; for (var i = 0; i < grado - 1; i++) r.push(0); r.push(1);
    var raiz = 1;
    for (i = 0; i < grado; i++) {
      for (var j = 0; j < r.length; j++) { r[j] = gfMul(r[j], raiz); if (j + 1 < r.length) r[j] ^= r[j + 1]; }
      raiz = gfMul(raiz, 0x02);
    }
    return r;
  }
  function rsResto(datos, divisor) {
    var r = divisor.map(function () { return 0; });
    datos.forEach(function (b) {
      var f = b ^ r.shift(); r.push(0);
      divisor.forEach(function (c, i) { r[i] ^= gfMul(c, f); });
    });
    return r;
  }

  function qrMatriz(texto) {
    var bytes = utf8(String(texto));
    var ver = 1;
    for (; ver <= 10; ver++) {
      var bitsCnt = 4 + 8 + bytes.length * 8;
      if (bitsCnt <= (Math.floor(modulosDatos(ver) / 8) - ECC_M[ver] * BLOQUES_M[ver]) * 8) break;
    }
    if (ver > 10) throw new Error('Texto demasiado largo para el QR');
    var size = ver * 4 + 17;

    // 1) bits de datos
    var bits = [];
    function push(val, len) { for (var i = len - 1; i >= 0; i--) bits.push((val >>> i) & 1); }
    push(4, 4); push(bytes.length, 8); bytes.forEach(function (b) { push(b, 8); });
    var capBits = (Math.floor(modulosDatos(ver) / 8) - ECC_M[ver] * BLOQUES_M[ver]) * 8;
    push(0, Math.min(4, capBits - bits.length));
    while (bits.length % 8) bits.push(0);
    for (var pad = 0xEC; bits.length < capBits; pad ^= 0xEC ^ 0x11) push(pad, 8);
    var datos = [];
    for (var i = 0; i < bits.length; i += 8) {
      var v = 0; for (var k = 0; k < 8; k++) v = (v << 1) | bits[i + k]; datos.push(v);
    }

    // 2) Reed-Solomon e intercalado
    var nb = BLOQUES_M[ver], eccLen = ECC_M[ver];
    var crudas = Math.floor(modulosDatos(ver) / 8);
    var cortos = nb - (crudas % nb), largoCorto = Math.floor(crudas / nb);
    var div = rsDivisor(eccLen), bloques = [], p = 0;
    for (i = 0; i < nb; i++) {
      var d = datos.slice(p, p + largoCorto - eccLen + (i < cortos ? 0 : 1)); p += d.length;
      var ecc = rsResto(d, div);
      if (i < cortos) d.push(0);
      bloques.push(d.concat(ecc));
    }
    var todo = [];
    for (i = 0; i < bloques[0].length; i++) {
      for (var j = 0; j < nb; j++) if (i !== largoCorto - eccLen || j >= cortos) todo.push(bloques[j][i]);
    }

    // 3) matriz
    var mod = [], func = [];
    for (i = 0; i < size; i++) { mod.push(new Array(size).fill(false)); func.push(new Array(size).fill(false)); }
    function setF(x, y, oscuro) { mod[y][x] = oscuro; func[y][x] = true; }
    for (i = 0; i < size; i++) { setF(6, i, i % 2 === 0); setF(i, 6, i % 2 === 0); }
    function finder(cx, cy) {
      for (var dy = -4; dy <= 4; dy++) for (var dx = -4; dx <= 4; dx++) {
        var dist = Math.max(Math.abs(dx), Math.abs(dy)), xx = cx + dx, yy = cy + dy;
        if (xx >= 0 && xx < size && yy >= 0 && yy < size) setF(xx, yy, dist !== 2 && dist !== 4);
      }
    }
    finder(3, 3); finder(size - 4, 3); finder(3, size - 4);
    var al = posAlineacion(ver), na = al.length;
    for (i = 0; i < na; i++) for (j = 0; j < na; j++) {
      if ((i === 0 && j === 0) || (i === 0 && j === na - 1) || (i === na - 1 && j === 0)) continue;
      for (var dy = -2; dy <= 2; dy++) for (var dx = -2; dx <= 2; dx++) setF(al[i] + dx, al[j] + dy, Math.max(Math.abs(dx), Math.abs(dy)) !== 1);
    }
    function formato(mascara) {
      var d = (0 << 3) | mascara;               // nivel M = 0
      var r = d; for (var q = 0; q < 10; q++) r = (r << 1) ^ ((r >>> 9) * 0x537);
      var b = ((d << 10) | r) ^ 0x5412;
      for (q = 0; q <= 5; q++) setF(8, q, bit(b, q));
      setF(8, 7, bit(b, 6)); setF(8, 8, bit(b, 7)); setF(7, 8, bit(b, 8));
      for (q = 9; q < 15; q++) setF(14 - q, 8, bit(b, q));
      for (q = 0; q < 8; q++) setF(size - 1 - q, 8, bit(b, q));
      for (q = 8; q < 15; q++) setF(8, size - 15 + q, bit(b, q));
      setF(8, size - 8, true);
    }
    formato(0);
    if (ver >= 7) {
      var r2 = ver; for (i = 0; i < 12; i++) r2 = (r2 << 1) ^ ((r2 >>> 11) * 0x1F25);
      var vb = (ver << 12) | r2;
      for (i = 0; i < 18; i++) { var a = size - 11 + (i % 3), b2 = Math.floor(i / 3); setF(a, b2, bit(vb, i)); setF(b2, a, bit(vb, i)); }
    }
    // palabras de datos en zigzag
    var idx = 0;
    for (var right = size - 1; right >= 1; right -= 2) {
      if (right === 6) right = 5;
      for (var vert = 0; vert < size; vert++) for (j = 0; j < 2; j++) {
        var x = right - j, arriba = ((right + 1) & 2) === 0, y = arriba ? size - 1 - vert : vert;
        if (!func[y][x] && idx < todo.length * 8) { mod[y][x] = bit(todo[idx >>> 3], 7 - (idx & 7)); idx++; }
      }
    }
    function mascara(m) {
      for (var y = 0; y < size; y++) for (var x = 0; x < size; x++) {
        var inv;
        switch (m) {
          case 0: inv = (x + y) % 2 === 0; break;
          case 1: inv = y % 2 === 0; break;
          case 2: inv = x % 3 === 0; break;
          case 3: inv = (x + y) % 3 === 0; break;
          case 4: inv = (Math.floor(x / 3) + Math.floor(y / 2)) % 2 === 0; break;
          case 5: inv = x * y % 2 + x * y % 3 === 0; break;
          case 6: inv = (x * y % 2 + x * y % 3) % 2 === 0; break;
          default: inv = ((x + y) % 2 + x * y % 3) % 2 === 0;
        }
        if (!func[y][x] && inv) mod[y][x] = !mod[y][x];
      }
    }
    function penalidad() {
      var pen = 0, x, y, run, col;
      for (var t = 0; t < 2; t++) {            // filas y columnas
        for (y = 0; y < size; y++) {
          run = 1; col = t ? mod[0][y] : mod[y][0];
          var linea = [col ? 1 : 0];
          for (x = 1; x < size; x++) {
            var c = t ? mod[x][y] : mod[y][x];
            linea.push(c ? 1 : 0);
            if (c === col) { run++; if (run === 5) pen += 3; else if (run > 5) pen++; } else { col = c; run = 1; }
          }
          var s = linea.join('');
          var m3 = s.match(/(?=(10111010000|00001011101))/g); if (m3) pen += 40 * m3.length;
        }
      }
      for (y = 0; y < size - 1; y++) for (x = 0; x < size - 1; x++) {
        var c0 = mod[y][x]; if (c0 === mod[y][x + 1] && c0 === mod[y + 1][x] && c0 === mod[y + 1][x + 1]) pen += 3;
      }
      var negros = 0; mod.forEach(function (f) { f.forEach(function (c) { if (c) negros++; }); });
      var total = size * size;
      pen += (Math.ceil(Math.abs(negros * 20 - total * 10) / total) - 1) * 10;
      return pen;
    }
    var mejor = 0, mejorPen = Infinity;
    for (var m = 0; m < 8; m++) {
      mascara(m); formato(m);
      var pn = penalidad(); if (pn < mejorPen) { mejorPen = pn; mejor = m; }
      mascara(m);
    }
    mascara(mejor); formato(mejor);
    return mod;
  }
  global.qrMatriz = qrMatriz;
})(typeof window !== 'undefined' ? window : globalThis);
