import {spawnSync} from 'node:child_process'
import {fileURLToPath} from 'node:url'
const entry = fileURLToPath(new URL('./native_methodology.py', import.meta.url))
const op = spawnSync(process.env.PYTHON || 'python', ['-B', entry, ...process.argv.slice(2)], {stdio:'inherit',shell:false})
if (op.error) throw op.error
process.exitCode = op.status ?? 1
