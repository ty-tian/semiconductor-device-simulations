# GitHub 上传指引（新手版）

本地仓库已经准备好：21 个文件、首次提交完成。你只需要做 4 步，全部在浏览器和一个命令里完成。

## 第 1 步：注册 GitHub 账号

1. 打开 https://github.com/signup
2. 用常用邮箱注册（建议用 `24013972@mail.ecust.edu.cn` 或你的常用邮箱）
3. 用户名建议用拼音，例如 `tianyu-tian` 或 `ty-tian-ecust`——面试官会看到这个名字，尽量正式
4. 完成邮箱验证

## 第 2 步：在网页上创建新仓库

1. 登录后，点右上角 `+` → `New repository`
2. 填写：
   - Repository name：`semiconductor-device-simulations`
   - Description（可复制）：`Python simulations of PN junction and power MOSFET characteristics for semiconductor device R&D`
   - 选 **Public**（公开，面试官才能看到）
   - **不要**勾选 "Add a README file" / ".gitignore" / "license"——本地已有，勾了会冲突
3. 点 `Create repository`
4. 创建后会看到一个远程仓库地址，形如：
   `https://github.com/你的用户名/semiconductor-device-simulations.git`
   复制这个地址

## 第 3 步：用一条命令推送

在 WorkBuddy 里把下面命令发给我，我会替你执行（把 `你的用户名` 换成第 2 步复制的地址）：

```
把本地仓库 C:/Users/田宇涵/WorkBuddy/2026-12-08-15-44-37/semiconductor-device-simulations 关联到远程地址 https://github.com/你的用户名/semiconductor-device-simulations.git 并推送到 main 分支
```

如果你是自己操作，打开终端（Git Bash 或 PowerShell），执行：

```bash
cd "C:/Users/田宇涵/WorkBuddy/2026-12-08-15-44-37/semiconductor-device-simulations"
git remote add origin https://github.com/你的用户名/semiconductor-device-simulations.git
git branch -M main
git push -u origin main
```

推送时会弹出 GitHub 登录窗口：
- 网页版：点 `Sign in with your browser`，按提示授权
- 如果要求 Personal Access Token，去 https://github.com/settings/tokens 生成（勾选 `repo` 权限），把 token 当密码粘贴（token 只显示一次，先复制保存）

## 第 4 步：验证并写进简历

1. 打开 `https://github.com/你的用户名/semiconductor-device-simulations`，确认能看到 README 和两个项目目录
2. 把链接发给我，我在简历"器件仿真项目"里加上可点击的 GitHub 地址

## 常见问题

- **推送时报 `Authentication failed`**：用户名对了但密码要用 token，不能用 GitHub 登录密码
- **推送时报 `repository not found`**：检查远程地址的用户名是否写错，或仓库是否已创建为 Public
- **想改成私有**：仓库 Settings → 拉到最下面 Danger Zone → Change visibility，但私有仓库面试官看不到，不建议
- **用户名写错了想改**：GitHub Settings → Account → Change username，改后远程地址也会变，需重新 `git remote set-url origin 新地址`
