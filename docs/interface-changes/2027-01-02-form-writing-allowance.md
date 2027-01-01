## 2027-01-02: what writing a form may cost

Pieces: catallax-features (forms), every caller that saves a form

Change: writing a form is allowed 17,000 work units a face. A form may have 2,000 faces, so a caller that saves one gives the write at least 34 million; the application's 100 million covers it. Measured on a 24-thread desktop, a form of 2,000 faces with a hard point each takes 26 million work and 11 to 12 s to write, and 1.3 s to open again (its 37 MB file is opened outside the allowance, as any file over 20 MB is).

Why: since one writer writes every body, the written file is read back and each curve on a face checked against its edge, about 12,700 a face. The earlier figure, 10,000, was the default of 20 million shared over 2,000 faces.

Migration: a caller that gave a form's write less than 17,000 a face raises it.
