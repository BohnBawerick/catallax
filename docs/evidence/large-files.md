# Large files

Files that took more than 4 GB or 300 s to open, save or open again. Measured on 29 December 2026 on one thread: the engine uses no more to open and save. The files are other people's work, so none is stored here. The numbers name files of the step census.

## Root cause and class

What was done for one body went over the whole file, and what was worked out for one body was kept until the last. A file of many bodies then costs its size times its bodies. The class is every file with many bodies, many free edges or much text, whatever its shapes.

| Cause | Cure |
| --- | --- |
| The writer of a body looked at every entity and every row of evidence of the file | The file is indexed once for all its bodies |
| Sewing compared each free edge with every other, and went over the body for each pair it joined | An edge is looked for in the cells of space round the start of its partner. All joins are entered in one pass |
| The check for poles went over the traces of all bodies for each boundary | It reads the traces of its own body, once |
| A saved document wrote each body as text, parsed it and asked again on which side its faces lie | The entities are handed over. Only a body that closes once it is sewn is asked, since nothing could tell before |
| The writer read all numbers of a spline to learn that it is one | It reads its name |
| Curves and surfaces read for one body were kept for all | They are let go of once the body has its answer. One that ran out of its share is tried again, and keeps them until then |
| A parameter took 48 bytes, its text apart, and each type name was held again | It takes 24 with a number of up to 28 characters in it. A name is held once |
| The text was held a second time without its comments | Statements are read one after the other |
| A saved body listed 17 samples for each side of each edge | The curve on the face that the file has says the same |
| Opening made the body of the [one solid model](one-solid-model.md) for every body and kept it, for sheets too, which nothing asks for | It is made when it is first asked for |

## Result

Each file is opened, saved and opened again, and all of it stays in memory. Before is `77a672a53`, in seconds by the clock. After is in processor seconds, since the machine was shared by many at the time. The work runs on one thread, so on a free machine the two are about the same.

| File | Text | Bodies | Before | After |
| --- | ---: | ---: | --- | --- |
| 00000414 | 204 MB | 11,944 | open 2.9 GB, save not done in 1,450 s | 4.0 GB in all, 242 s |
| 00001054 | 48 MB | 100 | 2.7 GB, 130 s | 1.2 GB, 101 s |
| 00003171 | 62 MB | 3,437 | 2.7 GB, 486 s | 1.4 GB, 58 s |
| 00005427 | 108 MB | 505 | save refused for its work | 1.8 GB, 85 s |
| 00006483 | 194 MB | 11,643 | not done in 900 s | 3.5 GB, 121 s |
| 00007694 | 48 MB | 210 | opens in 338 s, one body refused | all three in 19 s, every body |

**The solid of each body.** With it made at opening, 00000959 took 6.3 GB to open, 00001054 1.8 GB and 00000414 10.5 GB. Without it they take 0.5, 0.4 and 1.2 GB. A body that is edited or weighed still gets it, once.

**Saving sewn bodies.** About four fifths of the time that 00001054 takes to save goes into the question on which side its faces lie. Its bodies are loose surfaces that close only once they are sewn, so this has to be asked. Most of that is the search for the nearest point of a turned surface, which starts anew for each place although one close by is known.

**Nothing else moved.** Before the one solid model came in, 3,425 files were run through both: the 422 of the 3D Builds list, 17 assemblies and 2,986 census files of up to 39 MB. No body came out in a lower tier. 36 files have a solid in a higher one and 3 a sheet that is exact now, since less work is spent before its proof. All that the other files save is the same to the byte, but for the report comments. Over all of them saving takes 29% of the time it did, and the largest memory of each adds up to 131 GB for 198.

A first version of this change left the question of the sides out for every body. The comparison showed two files with sewn bodies that were saved inside out. `a_sewn_body_is_saved_with_its_faces_the_right_way_round` keeps that.

## What still passes 4 GB

Four files of 280 to 504 MB of text, measured before the one solid model came in. All four open, save and open again.

| File | Text | Open | All three |
| --- | ---: | ---: | ---: |
| 00005586 | 280 MB | 1.2 GB | 5.2 GB |
| 00009272 | 329 MB | 3.5 GB | 9.5 GB |
| 00005642 | 466 MB | 6.0 GB | 10.0 GB |
| 00005641 | 504 MB | 6.1 GB | 10.4 GB |

Their memory is the text itself, the entities at 2 to 3 times the text, and what is measured of each edge: about 3 KB of samples for its two sides. A document that is saved also keeps the source's own geometry beside the written one, because the source's styles refer to it. To go on: keep the samples of a trace only where its curve is not straight in the parameters, and move the styles to the written faces.
